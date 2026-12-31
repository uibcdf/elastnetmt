"""Match distant spring weights by distance and domain in MBP and adenylate kinase."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np
from pyunitwizard.record import QuantityRecord

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

from . import adenylate_kinase as ak
from . import mbp_contacts as contacts
from . import mbp_footprint as fp
from . import mbp_geometry as geometry
from . import mbp_laws as study
from . import mbp_partner as mb
from . import mbp_range as ranges

PRIOR = ranges.PRIOR.with_name("2026-12-26-mbp-range.json")
PAIRS = {"MBP": ("1OMP", "1ANF"), "AdK": ("4AKE", "1AKE")}
SOURCES = {code: geometry.SOURCES[code] for code in PAIRS["MBP"]} | ak.SOURCES
KERNELS = ranges.KERNELS
PRIMARY = 0.15
WIDTHS = (1, 2, 4)
CONTROLS = ("free", "bridges", "distance", "joint")


def designs():
    """List the prespecified comparisons. Width indices refer to the length record."""
    for control in CONTROLS:
        yield control, 1, "mean", ranges.SHARES[1:]
    for width in (0, 2):
        for control in ("distance", "joint"):
            yield control, width, "mean", (PRIMARY,)
    for target in KERNELS:
        for control in CONTROLS[1:]:
            yield control, 1, target, (PRIMARY,)


def length_record(name, values):
    return QuantityRecord.from_quantity(
        puw.quantity(values, "angstrom"),
        field="distant_springs." + name,
        unit="angstrom",
    ).to_dict()


def read_lengths(name, data):
    value = QuantityRecord.from_dict(data).to_quantity(
        field="distant_springs." + name, unit="angstrom", dimensionality={"[L]": 1}
    )
    return puw.get_value(value, to_unit="angstrom")


def group_ids(bins, control, width):
    """A fine bin encodes the 1 Å interval and whether the pair is a bridge."""
    intervals, bridge = np.divmod(bins, 2)
    shell = intervals // width
    if control == "free":
        return np.zeros_like(bins)
    if control == "bridges":
        return bridge
    if control == "distance":
        return shell
    if control == "joint":
        return 2 * shell + bridge
    raise ValueError("Unknown constraint")


def totals(weights, groups):
    return np.stack([np.bincount(groups, weights=row) for row in weights])


def variation(weights):
    """Total variation distance between two normalized distant weight distributions."""
    return float(np.abs(weights[0] - weights[1]).sum() / 2)


def match(weights, groups, target):
    """Match the two positive distributions within occupied groups.

    Columns are the same unique distant pairs in both rows. The relative
    weights inside each group remain unchanged. Empty groups contribute
    zero and are never used as denominators.
    """
    if weights.shape != (2, len(groups)) or not np.all(
        np.isfinite(weights) & (weights > 0)
    ):
        raise ValueError("The distant laws must have identical positive support")
    sums = totals(weights, groups)
    goal = sums.mean(axis=0) if target == "mean" else sums[KERNELS.index(target)]
    balanced = weights * (goal[groups] / sums[:, groups])
    np.testing.assert_allclose(
        totals(balanced, groups), np.stack([goal, goal]), atol=1e-12, rtol=0
    )
    return balanced


def partition(rec, anchors):
    """Return the near matrix, distant pair indices, bin labels and raw distributions."""
    pairs = np.triu_indices(len(rec.ca), k=1)
    distances = msm.structure.get_distances(
        rec.source.system, selection=rec.ca, pbc=False
    )
    d = puw.get_value(distances, to_unit="angstrom")[0]
    np.testing.assert_array_equal(d[pairs] <= 12, rec.baseline[pairs])
    far = tuple(axis[~rec.baseline[pairs]] for axis in pairs)
    groups = [geometry.mapped_indices(rec.positions, ids) for ids in anchors["domains"]]
    across = contacts.interdomain_mask(len(rec.ca), groups)
    bins = 2 * np.floor(d[far] - 12).astype(int) + across[far]
    weights = {}
    for name, _, spring in study.distance_laws():
        if name in KERNELS:
            _, weights[name] = study.operator(rec, "all", spring)
    near = weights[KERNELS[0]] * rec.baseline
    near /= near.sum() / 2
    raw = np.stack([weights[name][far] for name in KERNELS])
    raw /= raw.sum(axis=1, keepdims=True)
    return near, far, bins, raw


def make_matrix(near, far, distant, share, budget):
    w = ((1 - share) * budget) * near
    w[far] = w[far[::-1]] = (budget * share) * distant
    return w


def solve(rec, increments, w, budget):
    model = geometry.weighted_graph(rec.source, rec.ca, "all", w)
    h = model.get_force_constant_matrix()
    np.testing.assert_allclose(np.trace(h) / 2, budget, atol=mb.ATOL, rtol=0)
    states = {"R": study.project(h, rec.loads)}
    for name, delta in increments.items():
        states[name] = study.project(h + delta, rec.loads)
    return states


def intact(entry, w, loads):
    """Keep all ligand coordinates and solve equilibrium without reduction."""
    model = fp.network(entry.system, entry.nodes, "RS", 12)
    weights = model.contact_weights.copy()
    weights[: len(w), : len(w)] = w
    atoms = model.atom_indices
    full = geometry.weighted_graph(entry, atoms, "all", weights)
    xyz = mb.coordinates(entry.system)[0, atoms]
    return study.constrained(full.get_force_constant_matrix(), xyz, loads)


def response_grid(rec, anchors, mobile, budget):
    near, far, bins, raw = partition(rec, anchors)
    increments = {k: entry.partners["S"] for k, entry in mobile.items()}
    grid = []
    for control, width, target, shares in designs():
        groups = group_ids(bins, control, WIDTHS[width])
        balanced = match(raw, groups, target)
        for share in shares:
            responses = {}
            for k, distant in zip(KERNELS, balanced, strict=True):
                w = make_matrix(near, far, distant, share, budget)
                row = dict(
                    bridge_share=float(distant[bins % 2 == 1].sum()),
                    states=solve(rec, increments, w, budget),
                )
                if share == PRIMARY and target == "mean" and width == 1 and mobile:
                    row["intact"] = {
                        key: intact(other.source, w, rec.loads)
                        for key, other in mobile.items()
                    }
                responses[k] = row
            grid.append(
                dict(
                    control=control,
                    width_index=width,
                    target=target,
                    share=share,
                    pair_variation=variation(balanced),
                    responses=responses,
                )
            )
    return dict(
        fine_counts=np.bincount(bins).tolist(),
        fine_weights=totals(raw, bins).tolist(),
        grid=grid,
    )


def anchors_for(code, prior):
    if code in ak.SOURCES:
        return ak.ANCHORS
    result = dict(prior["results"]["observed"][code]["anchors"])
    result["common_domains"] = prior["results"]["common"][code]["anchors"]["domains"]
    return result


def anchor_separation(system, ca, indices):
    """Distance between the two Cα centroids in Å on the mapped receptor."""
    first, second = indices
    distance = msm.structure.get_distances(
        system,
        selection=ca[first],
        selection_2=ca[second],
        center_of_atoms=True,
        center_of_atoms_2=True,
        structure_indices=0,
        pbc=False,
    )
    return float(puw.get_value(distance, to_unit="angstrom").item())


def prepare(code, path, anchors):
    entry = (
        ak.prepare(code, path) if code in ak.SOURCES else geometry.prepare(code, path)
    )
    rec, info = study.assemble(entry, entry.ids, anchors)
    mobile = {"RS": rec} if rec.partners else {}
    coupling = {"RS": info["S"]} if mobile else {}
    if code == "1AKE":
        xyz = mb.coordinates(entry.system)[0, rec.ca]
        other = ak.prepare(code, path, "B")
        repeat, second = study.assemble(other, other.ids, anchors)
        for key, nodes in entry.nodes.items():
            np.testing.assert_array_equal(nodes, other.nodes[key])
        np.testing.assert_array_equal(mb.coordinates(other.system)[0, repeat.ca], xyz)
        mobile["RB"] = repeat
        coupling["RB"] = second["S"]
    separations = []
    for groups in anchors.values():
        indices = [geometry.mapped_indices(entry.ids, g) for g in groups]
        separations.append(anchor_separation(entry.system, rec.ca, indices))
    meta = dict(
        names=entry.names,
        positions=entry.ids.tolist(),
        nodes={k: v.tolist() for k, v in entry.nodes.items() if k in ("R", "S")},
        anchors=anchors,
        reporters=list(anchors),
        separations=length_record(code + ".separations", separations),
        near_edges=int(rec.baseline.sum() // 2),
        coupling=coupling,
    )
    return rec, mobile, meta


def generate(paths):
    import ackredit

    ranges.verify(json.loads(PRIOR.read_text()))
    prior = json.loads(contacts.PRIOR.read_text())
    inputs = dict(zip(SOURCES, paths, strict=True))
    panels = {}
    with (
        ackredit.capture("Distant springs and interdomain weight") as capture,
        enm.attribution(),
    ):
        for family, codes in PAIRS.items():
            cases = {}
            for code in codes:
                anchors = anchors_for(code, prior)
                rec, mobile, meta = prepare(code, inputs[code], anchors)
                if not cases:
                    budget = meta["near_edges"]
                elif meta["names"] != cases[codes[0]]["input"]["names"]:
                    raise ValueError("Unmatched receptor sequence")
                cases[code] = dict(
                    input=meta, **response_grid(rec, anchors, mobile, budget)
                )
            panels[family] = dict(budget=budget, cases=cases)
        geometry.credit_sources()
        ak.credit_sources()
    return dict(
        range_sha256=mb.digest(PRIOR),
        sha256=SOURCES,
        structure_index=0,
        boundary=length_record("boundary", 12.0),
        intervals=length_record("intervals", list(WIDTHS)),
        panels=panels,
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )


def contrasts(panel, reporter="domains", ligand="RS"):
    """Return signed percent effects and absolute gaps in percentage points."""
    codes = next(pair for pair in PAIRS.values() if set(pair) == set(panel["cases"]))
    first, second = (panel["cases"][code] for code in codes)
    rows = {}
    for a, b in zip(first["grid"], second["grid"], strict=True):
        signed = {}
        for kernel in KERNELS:
            base = a["responses"][kernel]["states"]["R"]["variance"][reporter]
            states = b["responses"][kernel]["states"]
            isolated = states["R"]["variance"][reporter]
            coupled = states[ligand]["variance"][reporter]
            signed[kernel] = (
                study.percent(base, isolated),
                study.percent(isolated, coupled),
            )
        gap = [abs(x - y) for x, y in zip(*signed.values(), strict=True)]
        key = (a["control"], WIDTHS[a["width_index"]], a["target"], a["share"])
        rows[key] = dict(effects=signed, gaps=gap)
    return rows


def check_inputs(code, meta, prior):
    n = 214 if code in ak.SOURCES else 370
    anchors = anchors_for(code, prior)
    partners = {"1AKE": {"RS", "RB"}, "1ANF": {"RS"}}.get(code, set())
    if (
        meta["positions"] != list(range(1, n + 1))
        or len(meta["names"]) != n
        or meta["anchors"] != anchors
        or meta["reporters"] != list(anchors)
        or set(meta["coupling"]) != partners
    ):
        raise ValueError("Incorrect positions, anchors or ligand copies")
    nodes = meta["nodes"]
    if (
        set(nodes) != ({"R", "S"} if partners else {"R"})
        or len(nodes["R"]) != n
        or len(nodes.get("S", [])) != {"1ANF": 23, "1AKE": 57}.get(code, 0)
        or np.any(np.diff(nodes["R"] + nodes.get("S", [])) <= 0)
    ):
        raise ValueError("Invalid source atom map")
    if code not in ak.SOURCES:
        source = prior["inputs"][code]
        if meta["names"] != source["names"] or any(
            v != source["node_atoms"][k] for k, v in nodes.items()
        ):
            raise ValueError("Changed MBP atoms")
    distances = read_lengths(code + ".separations", meta["separations"])
    if distances.shape != (len(anchors),) or not np.all(
        np.isfinite(distances) & (distances > 0)
    ):
        raise ValueError("Invalid anchor separation")
    for info in meta["coupling"].values():
        if not (
            0 < info["relaxed_half_trace"] <= info["cross_edges"]
            and info["internal_edges"] > 0
        ):
            raise ValueError("Invalid relaxed increment")


def check_response(row, meta, intact_check, reference):
    states = row["states"]
    keys = set(meta["reporters"])
    required = set(meta["coupling"])
    if set(states) != {"R", *required} or set(row.get("intact", {})) != (
        required if intact_check else set()
    ):
        raise ValueError("Incomplete ligand comparison")
    for name, state in states.items():
        study.check_spectrum(state, keys)
        values = state["variance"]
        if values is None:
            raise ValueError("Extra free motion")
        if any(values[k] > states["R"]["variance"][k] + mb.ATOL for k in keys):
            raise ValueError("Increased variance with mobile ligand")
        if reference is not None:
            expected = reference[name]["variance"]
            if any(abs(expected[k] - values[k]) > mb.ATOL for k in keys):
                raise ValueError("Original response changed")
        if intact_check and name != "R":
            full = row["intact"][name]
            study.check_values(full, keys)
            if any(abs(full[k] - values[k]) > mb.ATOL for k in keys):
                raise ValueError("Intact complex differs from reduction")


def check_grid(code, case, prior):
    """Reconstruct all bridge fractions using the stored 1 Å mass histograms."""
    meta = case["input"]
    n = len(meta["positions"])
    counts = np.asarray(case["fine_counts"])
    w = np.asarray(case["fine_weights"])
    if (
        counts.ndim != 1
        or np.any(counts < 0)
        or counts.dtype.kind not in "iu"
        or counts.sum() + meta["near_edges"] != n * (n - 1) // 2
        or w.shape != (2, len(counts))
        or not np.all(np.isfinite(w) & (w >= 0))
        or np.any((w > 0) != (counts > 0))
        or not np.allclose(w.sum(axis=1), 1, rtol=0, atol=1e-12)
    ):
        raise ValueError("Invalid distant pair distribution")
    bins = np.flatnonzero(counts)
    initial = {}
    if code in prior["results"]:
        initial = {
            (row["share"], row["far"]): row["states"]
            for row in prior["results"][code]["grid"]
            if row["near"] == KERNELS[0]
        }
    grid = iter(case["grid"])
    for control, width, target, shares in designs():
        groups = group_ids(bins, control, WIDTHS[width])
        balanced = match(w[:, bins], groups, target)
        # Aggregating pairs into bins cannot increase total variation.
        minimum = variation(balanced)
        observed = None
        for p in shares:
            item = next(grid, None)
            if (
                item is None
                or (item["control"], item["width_index"], item["target"], item["share"])
                != (control, width, target, p)
                or set(item["responses"]) != set(KERNELS)
            ):
                raise ValueError("Changed calibration grid")
            if not minimum - 1e-12 <= item["pair_variation"] <= 1 + 1e-12 or (
                observed is not None and item["pair_variation"] != observed
            ):
                raise ValueError("Inconsistent variation among distant weights")
            observed = item["pair_variation"]
            for i, k in enumerate(KERNELS):
                row = item["responses"][k]
                if (
                    not abs(row["bridge_share"] - balanced[i, bins % 2 == 1].sum())
                    <= 1e-12
                ):
                    raise ValueError("Changed bridge weight")
                baseline = (
                    initial.get((p, k)) if control == "free" or target == k else None
                )
                check_response(
                    row,
                    meta,
                    p == PRIMARY and width == 1 and target == "mean",
                    baseline,
                )
                if control == "free":
                    initial[p, k] = row["states"]
    if next(grid, None) is not None:
        raise ValueError("Unplanned calibration row")


def verify(data):
    prior = json.loads(PRIOR.read_text())
    ranges.verify(prior)
    geometry_record = json.loads(contacts.PRIOR.read_text())
    if (
        data["range_sha256"] != mb.digest(PRIOR)
        or data["sha256"] != SOURCES
        or data["structure_index"] != 0
        or set(data["panels"]) != set(PAIRS)
    ):
        raise ValueError("Unexpected calibration sources")
    if (
        not np.array_equal(read_lengths("intervals", data["intervals"]), WIDTHS)
        or read_lengths("boundary", data["boundary"]) != 12
    ):
        raise ValueError("Changed distance convention")
    summaries = {}
    for family, codes in PAIRS.items():
        panel = data["panels"][family]
        cases = panel["cases"]
        if (
            set(cases) != set(codes)
            or panel["budget"] != cases[codes[0]]["input"]["near_edges"]
        ):
            raise ValueError("Changed receptor budget")
        if cases[codes[0]]["input"]["names"] != cases[codes[1]]["input"]["names"]:
            raise ValueError("Incompatible constructs")
        for code in codes:
            check_inputs(code, cases[code]["input"], geometry_record)
            check_grid(code, cases[code], prior)
        result = contrasts(panel)
        summaries[family] = {
            control: result[control, 2, "mean", PRIMARY]["gaps"] for control in CONTROLS
        }
    return summaries


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--measure",
        nargs=4,
        metavar=("1OMP.pdb", "1ANF.pdb", "4AKE.cif", "1AKE.cif"),
        type=Path,
    )
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = (
        generate(args.measure) if args.measure else json.loads(args.check.read_text())
    )
    summary = verify(result)
    print(json.dumps(result if args.measure else summary, indent=2, allow_nan=False))
