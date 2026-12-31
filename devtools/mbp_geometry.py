"""Separate MBP geometry, site and partner effects on fixed receptor axes."""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._ackredit import record

from . import mbp_footprint as fp
from . import mbp_observations as obs
from . import mbp_partner as mb

FOOTPRINT = fp.PREVIOUS.with_name("2026-12-26-footprint.json")
SOURCES = {
    "1OMP": "847028850318dae7726ef7e7c8b8100b434ed60efd0ac75063bb563bd6889f94",
    "1ANF": "1b9545776b2c1d53895215af3ab29c3e798f642eccf451c24fc291d2a647a0f7",
    "3PGF": mb.SOURCE,
}
CONDITIONS = {"1OMP": ("R",), "1ANF": ("R", "RS"), "3PGF": mb.CONDITIONS}
REPORTERS = ("domains", "wall")
PROBE_RESIDUES = (278, 322)


@dataclass
class Entry:
    code: str
    system: object
    nodes: dict
    ids: np.ndarray
    names: list
    wall: list


def prepare(code, path):
    if mb.digest(path) != SOURCES[code]:
        raise ValueError(f"Unexpected {code} source")
    if code == "3PGF":
        system, atoms, nodes, _ = mb.prepare(path)
    else:
        system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
        alt = msm.get(system, element="atom", alternate_location=True)
        if alt is not None and alt[0]:
            raise ValueError("Unexpected alternate sites")
        receptor = 'chain_id=="A" and group_type=="amino acid"'
        atoms = {"R": np.asarray(msm.select(system, selection=receptor))}
        nodes = {
            "R": np.asarray(
                msm.select(system, selection=receptor + ' and atom_name=="CA"')
            )
        }
        sugar = np.asarray(msm.select(system, selection='group_name=="GLC"'))
        if len(sugar) != (23 if code == "1ANF" else 0):
            raise ValueError("Unexpected sugar occupancy")
        if len(sugar):
            if set(msm.get(system, element="atom", selection=sugar, chain_id=True)) != {
                "B"
            }:
                raise ValueError("Unexpected sugar chain")
            nodes["S"] = sugar
    ids, names = msm.get(
        system, element="atom", selection=nodes["R"], group_id=True, group_name=True
    )
    ids = np.asarray(ids, dtype=int)
    if code != "3PGF":
        np.testing.assert_array_equal(ids, np.arange(1, 371))
    wall = []
    if "S" in nodes:
        nodes["C"] = mb.maltose_carbons(system, nodes["S"])
        pairs, _ = obs.neighbors(system, atoms["R"], nodes["S"])
        numbers = msm.get(
            system, element="atom", selection=np.unique(pairs[:, 0]), group_id=True
        )
        wall = sorted(set(map(int, numbers)))
    return Entry(code, system, nodes, ids, list(names), wall)


def matching(sequences):
    """Validate identities at each position, including the known construct change."""
    first, second, third = (sequences[k] for k in SOURCES)
    if first != second or list(first) != list(range(1, 371)):
        raise ValueError("Unmatched 1OMP and 1ANF constructs")
    if list(third) != [*range(1, 166), *range(175, 368)]:
        raise ValueError("Unexpected 3PGF coverage")
    changes = {k: (first[k], v) for k, v in third.items() if v != first[k]}
    if changes != {367: ("ARG", "ASN")}:
        raise ValueError("Unexpected substitutions")
    return [int(k) for k in third if k not in changes]


def mapped_indices(ids, positions):
    indices = np.searchsorted(ids, positions)
    if np.any(indices >= len(ids)) or not np.array_equal(ids[indices], positions):
        raise ValueError("Missing positions on receptor axis")
    return indices


def reporters(ids, wall):
    domains = mb.domain_axes(ids)
    site = mapped_indices(ids, wall)
    sides = [np.intersect1d(group, site) for group in domains]
    if [len(group) for group in sides] != [7, 7]:
        raise ValueError("Unmatched sugar wall")
    return dict(domains=domains, wall=sides)


def solve(model, loads):
    """Measure both full-spectrum responses, with zero force on all partner nodes."""
    eigenvalues = model.get_eigenvalues(include_rigid_modes=True)
    if np.count_nonzero(eigenvalues == 0) != 6 or eigenvalues[6] <= mb.ATOL:
        raise ValueError("Expected a stable six-mode rigid complement")
    matrix = model.get_force_constant_matrix()
    result = {}
    for key, load in loads.items():
        force = np.zeros((model.n_nodes, 3))
        force[: len(load)] = load
        motion = model.respond_to_force(force)
        np.testing.assert_allclose(
            matrix @ motion.ravel(), force.ravel(), atol=mb.ATOL, rtol=0
        )
        result[key] = float(np.sum(force * motion))
    return result


def measure(source, nodes, ids, xyz, loads, cutoff, common):
    n = len(ids)
    models = {}
    measured, edges = {}, {}
    conditions = CONDITIONS[source.code]
    if common and "S" in nodes:
        conditions = (*conditions, "RC")
    for key in conditions:
        model = fp.network(source.system, nodes, key, cutoff)
        if key in fp.BASES:
            models[key] = model
        np.testing.assert_array_equal(model.contacts[:n, :n], models["R"].contacts)
        if key == "RSF":
            end = n + len(nodes["F"])
            if model.contacts[n:end, end:].any():
                raise ValueError("Direct F–S contacts")
        measured[key] = solve(model, loads)
        edges[key] = int(model.contacts[:n, n:].sum())
        if key == "RS" and common:
            reduced = fp.relaxed(model, n)
            for reporter, force in loads.items():
                np.testing.assert_allclose(
                    mb.variance(reduced, xyz, force),
                    measured[key][reporter],
                    atol=mb.ATOL,
                    rtol=0,
                )
    if common and source.wall:
        patch = nodes["R"][mapped_indices(ids, source.wall)]
        spring = enm.FootprintSpring(atom_indices=patch, added_weight=edges["RS"])
        implicit = fp.network(source.system, nodes, "R", cutoff, spring)
        np.testing.assert_array_equal(implicit.contacts, models["R"].contacts)
        delta = (
            implicit.get_force_constant_matrix()
            - models["R"].get_force_constant_matrix()
        )
        np.testing.assert_allclose(
            np.trace(delta) / 2, edges["RS"], atol=mb.ATOL, rtol=0
        )
        measured["implicit"] = solve(implicit, loads)
    return models, dict(
        variance=measured,
        receptor_edges=int(models["R"].contacts.sum() // 2),
        cross_edges=edges,
    )


def transfer(source, nodes, ids, models, cutoff, force, sites, extra):
    """Apply the same absolute reinforcement to identical source positions."""
    result = {}
    for name, residues in sites.items():
        patch = mapped_indices(ids, residues)
        law = enm.FootprintSpring(atom_indices=nodes["R"][patch], added_weight=extra)
        values = {}
        for key, base in models.items():
            model = fp.network(source.system, nodes, key, cutoff, law)
            np.testing.assert_array_equal(model.contacts, base.contacts)
            matrix = model.get_force_constant_matrix()
            increment = np.trace(matrix - base.get_force_constant_matrix()) / 2
            np.testing.assert_allclose(increment, extra, atol=mb.ATOL, rtol=0)
            coords = mb.coordinates(source.system)[0, model.atom_indices]
            load = np.zeros_like(coords)
            load[: len(force)] = force
            values[key] = mb.variance(matrix, coords, load)
        inside = int(models["R"].contacts[np.ix_(patch, patch)].sum() // 2)
        result[name] = dict(internal_edges=inside, variance=values)
    return result


def weighted_graph(entry, ca, cutoff, matrix):
    """Apply a symmetric weight matrix on a sorted receptor atom axis."""

    def weights(distances, pairs):
        i, j = np.searchsorted(ca, pairs).T
        return matrix[i, j].astype(float)

    model = fp.network(entry.system, {"R": ca}, "R", cutoff, weights)
    np.testing.assert_array_equal(model.contact_weights, matrix)
    return model


def frozen_graph(entry, ca, cutoff, adjacency, loads):
    """Keep only contacts present in every geometry, in common Cα order."""
    model = weighted_graph(entry, ca, cutoff, adjacency)
    try:
        return solve(model, loads)
    except enm.DegenerateNetworkError:
        return None


def compare(entries, common, previous):
    sites = {"atomic": previous["matching"]["antibody"]}
    sites.update(
        {
            f"control_{i}": site
            for i, site in enumerate(previous["matching"]["selected"], 1)
        }
    )
    wall = previous["matching"]["maltose"]
    result, graphs = {}, {}
    for label in ("observed", "common"):
        result[label] = {}
        for code, entry in entries.items():
            ids = np.asarray(common) if label == "common" else entry.ids
            ca = entry.nodes["R"][mapped_indices(entry.ids, ids)]
            nodes = dict(entry.nodes, R=ca)
            xyz = mb.coordinates(entry.system)[0, ca]
            anchors = reporters(ids, wall)
            loads = {k: mb.load_vector(xyz, groups) for k, groups in anchors.items()}
            distances = {
                k: float(np.linalg.norm(mb.centre_vector(xyz, groups)))
                for k, groups in anchors.items()
            }
            runs = []
            for ref in previous["results"]:
                cutoff = ref["cutoff_angstrom"]
                models, row = measure(
                    entry, nodes, ids, xyz, loads, cutoff, label == "common"
                )
                if label == "common":
                    graphs.setdefault(cutoff, {})[code] = (
                        ca,
                        loads,
                        models["R"].contacts,
                    )
                    unit = next(x for x in ref["comparisons"] if x["weight"] == 1)
                    budget = unit["budgets"]["relaxed"]
                    row["added_weight"] = budget
                    row["patches"] = transfer(
                        entry,
                        nodes,
                        ids,
                        models,
                        cutoff,
                        loads["domains"],
                        sites,
                        budget,
                    )
                runs.append(dict(cutoff_angstrom=cutoff, **row))
            result[label][code] = dict(
                anchors={
                    k: [ids[group].tolist() for group in groups]
                    for k, groups in anchors.items()
                },
                distances_angstrom=distances,
                runs=runs,
            )
    for cutoff, networks in graphs.items():
        shared = np.logical_and.reduce([x[2] for x in networks.values()])
        for code, (ca, loads, _) in networks.items():
            row = result["common"][code]["runs"][mb.CUTOFFS.index(cutoff)]
            row["shared_graph"] = dict(
                edges=int(shared.sum() // 2),
                variance=frozen_graph(entries[code], ca, cutoff, shared, loads),
            )
    return result


def contrast(a, b, c):
    return dict(
        geometry=b - a,
        coupling=c - b,
        combined=c - a,
        geometry_percent=100 * (b - a) / a,
        coupling_percent=100 * (c - b) / b,
        combined_percent=100 * (c - a) / a,
    )


def contrasts(results):
    rows = []
    for axis in ("observed", "common"):
        entries = results[axis]
        for index, cutoff in enumerate(mb.CUTOFFS):
            for key in REPORTERS:

                def value(code, condition):
                    return entries[code]["runs"][index]["variance"][condition][key]

                apo = value("1OMP", "R")
                bound = value("1ANF", "RS")
                r, rs, rf, rsf = (value("3PGF", k) for k in mb.CONDITIONS)
                row = dict(
                    axis=axis,
                    cutoff_angstrom=cutoff,
                    reporter=key,
                    maltose=contrast(apo, value("1ANF", "R"), bound),
                    maltose_3pgf=contrast(apo, r, rs),
                    antibody=contrast(bound, rs, rsf),
                    antibody_without_sugar=rf - r,
                    maltose_with_antibody=rsf - rf,
                )
                rows.append(row)
    return rows


def credit_probe():
    import ackredit

    doi = "10.1016/j.bpj.2024.01.033"
    ackredit.register_item(
        id=f"doi:{doi}",
        type="article",
        title="Measuring conformational equilibria in allosteric proteins with time-resolved tmFRET",
        doi=doi,
        year=2024,
    )
    ackredit.track_item(f"doi:{doi}", roles=["independent_probe_distance_experiment"])


def credit_sources(*, include_maltose_protocol=False, include_assembly=True):
    import ackredit

    if include_assembly:
        mb.credit_sources()
    for code, doi, title, authors, year in (
        (
            "1OMP",
            "10.1021/bi00159a003",
            "Crystallographic evidence of a large ligand-induced hinge-twist motion between the two domains of the maltodextrin binding protein involved in active transport and chemotaxis",
            ["Sharff, A. J.", "Rodseth, L. E.", "Spurlino, J. C.", "Quiocho, F. A."],
            1992,
        ),
        (
            "1ANF",
            "10.1016/S0969-2126(97)00253-0",
            "Extensive features of tight oligosaccharide binding revealed in high-resolution structures of the maltodextrin transport/chemosensory receptor",
            ["Quiocho, F. A.", "Spurlino, J. C.", "Rodseth, L. E."],
            1997,
        ),
    ):
        ackredit.register_item(
            id=f"doi:{doi}",
            type="article",
            doi=doi,
            title=title,
            authors=authors,
            year=year,
        )
        ackredit.track_item(
            f"doi:{doi}", roles=["experimental_structures"], context={"structure": code}
        )
    if include_maltose_protocol:
        credit_maltose_protocol()
    record("MBP source maps and sugar contacts", [f"molsysmt:{msm.__version__}"])


def credit_maltose_protocol():
    import ackredit

    revision = "47e5b86c9843b143d84d94392509ffd74cf30e69"
    key = f"ref:allomt:mbp_maltose:{revision}"
    ackredit.register_item(
        id=key,
        type="software",
        title="AlloMT MBP maltose calibration protocol",
        version=revision,
        url=f"https://git.uibcdf.org/MolI/allomt/src/commit/{revision}/devguide/validation/mbp_maltose_protocol.json",
    )
    ackredit.track_item(
        key,
        roles=["scientific_criterion"],
        context={
            "method": "maltose carbon and footprint controls",
            "implementation": "adaptation",
        },
    )


def generate(apo, bound, assembly):
    import ackredit

    previous = json.loads(FOOTPRINT.read_text())
    fp.verify(previous)
    with ackredit.capture("MBP geometry and coupling") as capture, enm.attribution():
        entries = {
            code: prepare(code, path)
            for code, path in zip(SOURCES, (apo, bound, assembly), strict=True)
        }
        common = matching(
            {
                code: dict(zip(entry.ids, entry.names, strict=True))
                for code, entry in entries.items()
            }
        )
        if entries["3PGF"].wall != previous["matching"]["maltose"]:
            raise ValueError("Changed 3PGF contact wall")
        results = compare(entries, common, previous)
        credit_sources(include_maltose_protocol=True)
    return dict(
        structure_index=0,
        sha256=SOURCES,
        footprint_sha256=mb.digest(FOOTPRINT),
        inputs={
            k: dict(
                positions=e.ids.tolist(),
                names=e.names,
                sugar_wall=e.wall,
                node_atoms={key: values.tolist() for key, values in e.nodes.items()},
            )
            for k, e in entries.items()
        },
        common_positions=common,
        results=results,
        contrasts=contrasts(results),
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )


def check_inputs(data, reference):
    if (
        data["sha256"] != SOURCES
        or data["structure_index"] != 0
        or data["footprint_sha256"] != mb.digest(FOOTPRINT)
        or set(data["inputs"]) != set(SOURCES)
    ):
        raise ValueError("Changed study inputs")
    wall = reference["matching"]["maltose"]
    expected_wall = {"1OMP": [], "1ANF": sorted([*wall, 344]), "3PGF": wall}
    seq = {}
    for code, entry in data["inputs"].items():
        ids, nodes = entry["positions"], entry["node_atoms"]
        seq[code] = dict(zip(ids, entry["names"], strict=True))
        if (
            sorted(seq[code]) != ids
            or len(nodes["R"]) != len(ids)
            or entry["sugar_wall"] != expected_wall[code]
        ):
            raise ValueError("Changed receptor or sugar wall")
        sizes = {"R": len(ids)}
        if code != "1OMP":
            sizes.update(S=23, C=12)
            if sorted(set(nodes["C"]).intersection(nodes["S"])) != nodes["C"]:
                raise ValueError("Carbon atoms outside maltose")
        if code == "3PGF":
            sizes["F"] = 436
            if nodes["R"] != reference["receptor_ca_indices"]:
                raise ValueError("3PGF node axis changed")
        if {key: len(v) for key, v in nodes.items()} != sizes:
            raise ValueError("Changed input components")
        ordered = [i for key in "RFS" for i in nodes.get(key, [])]
        if ordered != sorted(set(ordered)) or min(ordered) < 0:
            raise ValueError("Invalid atom map")
    if matching(seq) != data["common_positions"]:
        raise ValueError("Common axis changed")


def check_run(row, code, shared, ref, old):
    x, edges = row["variance"], row["cross_edges"]
    expected = set(CONDITIONS[code])
    if shared and code != "1OMP":
        expected.add("RC")
    if (
        row["cutoff_angstrom"] != ref["cutoff_angstrom"]
        or row["receptor_edges"] <= 0
        or set(edges) != expected
        or edges["R"] != 0
        or any(edges[k] <= 0 for k in expected - {"R"})
    ):
        raise ValueError("Changed receptor or partner graph")
    if "RSF" in expected and edges["RSF"] != edges["RF"] + edges["RS"]:
        raise ValueError("Inconsistent partner edges")
    if "RC" in expected:
        expected.add("implicit")
    if set(x) != expected or any(set(v) != set(REPORTERS) for v in x.values()):
        raise ValueError("Unmatched conditions or measurements")
    for key in REPORTERS:
        for values in x.values():
            value = values[key]
            if not np.isfinite(value) or not 0 < value <= x["R"][key] + mb.ATOL:
                raise ValueError("Invalid projected variance")
        for full, base in (("RS", "RC"), ("RSF", "RS"), ("RSF", "RF")):
            if full in x and base in x and x[full][key] > x[base][key] + mb.ATOL:
                raise ValueError("Positive coupling increased the variance")
    if not shared:
        if code == "3PGF":
            for k, condition in old["conditions"].items():
                if not abs(x[k]["domains"] - condition["relaxed_variance"]) <= mb.ATOL:
                    raise ValueError("Previous 3PGF response changed")
        return
    graph = row["shared_graph"]
    if not 0 < graph["edges"] <= row["receptor_edges"]:
        raise ValueError("Invalid common graph")
    if graph["variance"] is not None:
        for key in REPORTERS:
            value = graph["variance"][key]
            if not np.isfinite(value) or not value >= x["R"][key] - mb.ATOL:
                raise ValueError("Removing edges lowered compliance")
    unit = next(r for r in ref["comparisons"] if r["weight"] == 1)
    sites = set(unit["patches"]) - {"exclusive", "network"}
    if (
        row["added_weight"] != unit["budgets"]["relaxed"]
        or set(row["patches"]) != sites
    ):
        raise ValueError("Changed footprint or budget")
    for patch in row["patches"].values():
        if not 0 < patch["internal_edges"] <= 26 * 25 // 2 or set(
            patch["variance"]
        ) != set(fp.BASES).intersection(x):
            raise ValueError("Invalid site comparison")
        for k, v in patch["variance"].items():
            if not 0 < v <= x[k]["domains"] + mb.ATOL:
                raise ValueError("Invalid patch variance")


def verify(data):
    """Replay maps, graph checks and signed effects from the three saved records."""
    reference = json.loads(FOOTPRINT.read_text())
    fp.verify(reference)
    original = json.loads(fp.PREVIOUS.read_text())
    check_inputs(data, reference)
    results = data["results"]
    if set(results) != {"common", "observed"}:
        raise ValueError("Missing axis comparison")
    for axis, entries in results.items():
        shared = axis == "common"
        if set(entries) != set(SOURCES):
            raise ValueError("Missing structure")
        for code, entry in entries.items():
            ids = np.asarray(
                data["common_positions"]
                if shared
                else data["inputs"][code]["positions"]
            )
            groups = reporters(ids, reference["matching"]["maltose"])
            expected = {
                k: [ids[side].tolist() for side in v] for k, v in groups.items()
            }
            if entry["anchors"] != expected:
                raise ValueError("Changed reporter anchors")
            for key in REPORTERS:
                distance = entry["distances_angstrom"][key]
                if not np.isfinite(distance) or distance <= 0:
                    raise ValueError("Invalid centre distance")
            for row, ref, old in zip(
                entry["runs"], reference["results"], original["mechanics"], strict=True
            ):
                check_run(row, code, shared, ref, old)
        if shared:
            for i in range(len(mb.CUTOFFS)):
                counts = {
                    e["runs"][i]["shared_graph"]["edges"] for e in entries.values()
                }
                if len(counts) != 1:
                    raise ValueError("Common graph size changed")
    if data["contrasts"] != contrasts(results):
        raise ValueError("Changed A, B, C contrasts")
    return dict(
        common_positions=len(data["common_positions"]),
        cutoffs_angstrom=list(mb.CUTOFFS),
        contrasts=len(data["contrasts"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--measure", nargs=3, metavar=("1OMP.pdb", "1ANF.pdb", "3PGF.cif"), type=Path
    )
    mode.add_argument("--check", type=Path, help="Saved geometry record")
    args = parser.parse_args()
    result = (
        generate(*args.measure) if args.measure else json.loads(args.check.read_text())
    )
    summary = verify(result)
    print(json.dumps(result if args.measure else summary, indent=2, allow_nan=False))
