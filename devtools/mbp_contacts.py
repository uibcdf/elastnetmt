"""Post hoc restoration of contacts lost in the MBP graph intersection."""

import argparse
import json
from pathlib import Path

import numpy as np

import elastnetmt as enm

from . import mbp_footprint as fp
from . import mbp_geometry as geometry
from . import mbp_partner as mb

PRIOR = fp.PREVIOUS.with_name("2026-12-26-mbp-geometry.json")
AXES = {"common": tuple(geometry.SOURCES), "observed": ("1OMP", "1ANF")}


def interdomain_mask(n, domains):
    """Select only pairs connecting the two assigned sets of anchors."""
    left, right = domains
    across = np.zeros((n, n), dtype=bool)
    across[np.ix_(left, right)] = True
    return across | across.T


def split(native, shared, domains):
    """Separate additional N–C edges from every other added contact."""
    if np.any(shared & ~native):
        raise ValueError("Shared graph outside native contacts")
    extra = native & ~shared
    bridges = extra & interdomain_mask(len(native), domains)
    other = extra & ~bridges
    np.testing.assert_array_equal(shared | bridges | other, native)
    return bridges, other


def restore(entries, previous, axis, cutoff):
    graphs, inputs = {}, {}
    for code in AXES[axis]:
        source = entries[code]
        ids = (
            np.asarray(previous["common_positions"]) if axis == "common" else source.ids
        )
        ca = source.nodes["R"][geometry.mapped_indices(source.ids, ids)]
        model = fp.network(source.system, {"R": ca}, "R", cutoff)
        graphs[code] = model.contacts
        anchors = previous["results"][axis][code]["anchors"]
        groups = {
            k: [geometry.mapped_indices(ids, p) for p in v] for k, v in anchors.items()
        }
        xyz = mb.coordinates(source.system)[0, ca]
        loads = {k: mb.load_vector(xyz, v) for k, v in groups.items()}
        inputs[code] = (ca, groups["domains"], loads)

    shared = np.logical_and.reduce(list(graphs.values()))
    results = {}
    for code, native in graphs.items():
        ca, domains, loads = inputs[code]
        bridges, other = split(native, shared, domains)
        graphs_to_test = dict(
            shared=shared, bridges=shared | bridges, other=shared | other, native=native
        )
        results[code] = {
            key: dict(
                edges=int(graph.sum() // 2),
                variance=geometry.frozen_graph(entries[code], ca, cutoff, graph, loads),
            )
            for key, graph in graphs_to_test.items()
        }
    return dict(axis=axis, cutoff_angstrom=cutoff, conditions=results)


def generate(paths):
    import ackredit

    previous = json.loads(PRIOR.read_text())
    geometry.verify(previous)
    with ackredit.capture("MBP contact restoration") as capture, enm.attribution():
        entries = {
            code: geometry.prepare(code, path)
            for code, path in zip(geometry.SOURCES, paths, strict=True)
        }
        runs = [
            restore(entries, previous, axis, cutoff)
            for axis in AXES
            for cutoff in mb.CUTOFFS
        ]
        geometry.credit_sources()
    return dict(
        geometry_sha256=mb.digest(PRIOR),
        runs=runs,
        attribution=capture.attribution.to_dict(),
    )


def verify(data):
    previous = json.loads(PRIOR.read_text())
    geometry.verify(previous)
    if data["geometry_sha256"] != mb.digest(PRIOR):
        raise ValueError("Changed source comparison")
    keys = [(a, c) for a in AXES for c in mb.CUTOFFS]
    for (axis, cutoff), run in zip(keys, data["runs"], strict=True):
        entries = run["conditions"]
        if (axis, cutoff) != (run["axis"], run["cutoff_angstrom"]) or set(
            entries
        ) != set(AXES[axis]):
            raise ValueError("Missing structure or cutoff")
        if len({v["shared"]["edges"] for v in entries.values()}) != 1:
            raise ValueError("Changed intersection size")
        for code, states in entries.items():
            old = previous["results"][axis][code]["runs"][mb.CUTOFFS.index(cutoff)]
            counts = {k: v["edges"] for k, v in states.items()}
            if (
                set(states) != {"native", "shared", "bridges", "other"}
                or counts["native"] != old["receptor_edges"]
                or counts["bridges"] + counts["other"]
                != counts["native"] + counts["shared"]
                or not 0 < counts["shared"] <= min(counts["bridges"], counts["other"])
            ):
                raise ValueError("Inconsistent edge partition")
            if axis == "common" and counts["shared"] != old["shared_graph"]["edges"]:
                raise ValueError("Changed shared graph")
            for key in geometry.REPORTERS:
                values = {
                    k: v["variance"][key]
                    for k, v in states.items()
                    if v["variance"] is not None
                }
                if (
                    "native" not in values
                    or not abs(values["native"] - old["variance"]["R"][key]) <= mb.ATOL
                ):
                    raise ValueError("Changed native endpoint")
                if axis == "common":
                    reference = old["shared_graph"]["variance"]
                    if (reference is None) != ("shared" not in values) or (
                        reference is not None
                        and not abs(values["shared"] - reference[key]) <= mb.ATOL
                    ):
                        raise ValueError("Changed shared endpoint")
                if any(not np.isfinite(v) or v <= 0 for v in values.values()):
                    raise ValueError("Invalid variance")
                for k in ("bridges", "other"):
                    if "shared" in values and (
                        k not in values or values[k] > values["shared"] + mb.ATOL
                    ):
                        raise ValueError("Restoring contacts increased the variance")
                    if k in values and values["native"] > values[k] + mb.ATOL:
                        raise ValueError("Full graph increased the variance")
    return dict(
        comparisons=len(keys),
        networks=sum(4 * len(r["conditions"]) for r in data["runs"]),
    )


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
