"""Measure the 3PGF antibody response with and without maltose at fixed geometry."""

import argparse
import json
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import molsysmt as msm
import numpy as np
from pyunitwizard.record import QuantityRecord

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import interface_resolution as ir
from . import mbp_footprint as fp
from . import mbp_geometry as geom
from . import mbp_laws as laws
from . import mbp_observations as obs
from . import mbp_partner as mb
from .ligand_resolution import interface_scale

GEOMETRY = geom.FOOTPRINT.with_name("2026-12-26-mbp-geometry.json")
DONOR = geom.FOOTPRINT.with_name("2026-12-27-1tcd-interface.json")
PRIORS = (fp.PREVIOUS, geom.FOOTPRINT, GEOMETRY, DONOR)
HEAVY = 'group_type == "amino acid" and chain_id in ["A","B","C"] and atom_type != "H" and atom_type != "D"'
RADII = {"anm12": 12.0, "anm14": 14.0}
LOADS = ("domains", "wall", "remote")
FIELDS = (*LOADS, "interface")
CONTROLS = tuple(f"control_{i}" for i in range(1, 8))
ARMS = ("binary", "ca", "footprint")
MATCHES = ("unit", "nominal", "relaxed", "transferred")
REF = "count.raw"


def prior():
    base, sites, geometry = [json.loads(path.read_text()) for path in PRIORS[:3]]
    if (
        base["sha256"] != mb.SOURCE
        or sites["previous_sha256"] != mb.digest(fp.PREVIOUS)
        or geometry["footprint_sha256"] != mb.digest(geom.FOOTPRINT)
    ):
        raise ValueError("Incompatible 3PGF records")
    return base, sites["matching"], geometry["results"]["observed"]["3PGF"]


def transfer_weights():
    """Fix per-edge weights from both 1TCD copies without using any MBP data."""
    donor = json.loads(DONOR.read_text())
    ir.verify(donor)
    return {
        law: {
            name: sum(
                donor["results"][law][ch]["rows"][name + ".relaxed"]["weight"]
                for ch in "AB"
            )
            / 2
            for name in ARMS
        }
        for law in RADII
    }


def interface_articles():
    for doi, title, authors, year, role, context in ir.ARTICLES:
        if context.get("pdb") == "1TCD":
            context = {**context, "use": "source of transferred ANM weights"}
        yield doi, title, authors, year, role, context


def credit_sources():
    import ackredit

    with ackredit.scope("3PGF antibody comparison"):
        mb.credit_sources()
        for doi, title, authors, year, role, context in interface_articles():
            key = "doi:" + doi
            ackredit.register_item(
                id=key, type="article", doi=doi, title=title, authors=authors, year=year
            )
            ackredit.track_item(key, roles=[role], context=context)
        record("3PGF contact mapping", [f"molsysmt:{msm.__version__}"])


def count_contacts(source, atoms, nodes, base):
    """Compare the public count spring to independent heavy-atom neighbour lists."""
    groups = np.asarray(msm.get(source, element="atom", group_index=True))
    counts = np.zeros((len(nodes["R"]), len(nodes["F"])))
    r, f = [{g: i for i, g in enumerate(groups[nodes[k]])} for k in "RF"]
    for partner in "FS":
        pairs, _ = obs.neighbors(source, atoms["R"], atoms[partner], ir.CONTACT)
        np.testing.assert_array_equal(
            sorted(pairs.tolist()), sorted(base["geometry"]["contacts"][partner])
        )
        if partner == "F":
            for i, j in groups[pairs]:
                counts[r[i], f[j]] += 1
    spring = enm.AtomicContactSpring(
        cutoff=puw.quantity(ir.CONTACT, "angstrom"), selection=HEAVY
    )
    atomic = fp.network(source, nodes, "RF", "all", spring)
    atomic.get_force_constant_matrix()
    np.testing.assert_array_equal(atomic.contact_weights[: len(r), len(r) :], counts)
    return counts


def anchors(ids, old, sites, excluded):
    """Use one receptor axis for all occupancies, cutoffs and representations."""
    result = {
        name: [geom.mapped_indices(ids, side) for side in group]
        for name, group in old["anchors"].items()
    }
    avoid = np.isin(ids, [*sites["antibody"], *sites["maltose"], *excluded])
    result["remote"] = [g[~avoid[g]] for g in result["domains"]]
    if [len(g) for g in result["remote"]] != [83, 115]:
        raise ValueError("Unexpected remote groups")
    return result


@dataclass
class Experiment:
    source: object
    nodes: dict
    xyz: np.ndarray
    ids: list
    counts: np.ndarray
    loads: dict
    pairs: np.ndarray
    rigid: np.ndarray
    sites: dict

    @property
    def n(self):
        return len(self.ids)

    def readout(self, covariance):
        responses = {k: float(f @ covariance @ f) for k, f in self.loads.items()}
        site = ir.distances(covariance, self.xyz[self.nodes["R"]], self.pairs, 3)
        return dict(**responses, interface=float(site.mean()), pairs=site.tolist())

    def solve(self, model):
        """Check the intact complex and solve independently on the receptor axis."""
        matrix = model.get_force_constant_matrix()
        split = 3 * self.n
        xyz = self.xyz[model.atom_indices]
        if len(matrix) > split:
            # Positive environment plus six rigid modes in the Schur complement
            # implies exactly six zero modes in the intact system by inertia.
            np.linalg.cholesky(matrix[split:, split:])
        np.testing.assert_allclose(
            matrix @ ir.rigid_basis(xyz, 3), 0, atol=mb.ATOL, rtol=0
        )
        operator, cov = ir.relaxed(matrix, split, self.rigid)
        state = self.readout(cov)
        state["intact"] = laws.constrained(matrix, xyz, self.loads)
        return operator, state


def prepare(path):
    base, sites, old = prior()
    source, atoms, nodes, _ = mb.prepare(path)
    ids = np.asarray(
        msm.get(source, element="atom", selection=nodes["R"], group_id=True), int
    )
    xyz = mb.coordinates(source)[0]
    counts = count_contacts(source, atoms, nodes, base)
    network = fp.network(source, nodes, "RSF", 14)
    n = len(ids)
    neighbours = ids[np.any(network.contacts[:n, n:], axis=1)].tolist()
    groups = anchors(ids, old, sites, neighbours)
    loads = {k: mb.load_vector(xyz[nodes["R"]], g).ravel() for k, g in groups.items()}
    pairs = np.asarray(list(combinations(sites["antibody"], 2)))
    mapping = dict(
        nodes={k: v.tolist() for k, v in nodes.items()},
        receptor=ids.tolist(),
        contacts=[
            [int(ids[i]), int(nodes["F"][j]), int(counts[i, j])]
            for i, j in zip(*np.nonzero(counts), strict=True)
        ],
        network_neighbours=neighbours,
        anchors={k: [ids[g].tolist() for g in groups] for k, groups in groups.items()},
        pairs=pairs.tolist(),
    )
    experiment = Experiment(
        source,
        nodes,
        xyz,
        ids.tolist(),
        counts,
        loads,
        geom.mapped_indices(ids, pairs),
        ir.rigid_basis(xyz[nodes["R"]], 3),
        sites,
    )
    return experiment, mapping


def condense(matrix, n, touched):
    """First eliminate F nodes with no R springs, independent of the fitted weight."""
    nodes = np.concatenate([np.ones(n, dtype=bool), touched])
    keep = np.repeat(nodes, 3)
    a = matrix[np.ix_(keep, keep)]
    cross = matrix[np.ix_(keep, ~keep)]
    return a - cross @ np.linalg.solve(matrix[np.ix_(~keep, ~keep)], cross.T)


def scales(initial, links, target):
    factors = dict(unit=1.0, nominal=target["nominal"] / float(links.sum()))
    small = condense(initial.get_force_constant_matrix(), len(links), links.any(axis=0))
    try:
        factors["relaxed"] = interface_scale(small, len(links), target["relaxed"])
    except ValueError as exc:
        if "outside the tested cross-weight range" not in str(exc):
            raise
        factors["relaxed"] = None
    return factors


def supports(ids, receptor, sites):
    patches = fp.patches(sites, [])
    return {
        "footprint" if k == "atomic" else k: ir.edge_sets(ids, receptor, v, [])[
            "footprint"
        ]
        for k, v in patches.items()
        if k != "network"
    }


def addition(exp, h_joint, predicted, joint):
    """Evaluate the additive stiffness null using an inverse on the rigid complement."""
    q = exp.rigid @ exp.rigid.T
    null = exp.readout(np.linalg.inv(predicted + q) - q)
    return dict(
        operator_error=float(np.max(np.abs(predicted - h_joint))),
        pair_error=float(
            np.max(np.abs(np.subtract(null.pop("pairs"), joint["pairs"])))
        ),
        predicted=null,
    )


def panel(exp, law, shared, transferred):
    cutoff = int(RADII[law])
    source, nodes, n = exp.source, exp.nodes, exp.n
    units = {key: fp.network(source, nodes, key, cutoff) for key in mb.CONDITIONS}
    receptor, sugar, fragment, joint = [units[k].contact_weights for k in mb.CONDITIONS]
    stop = len(fragment)
    np.testing.assert_array_equal(joint[:stop, :stop], fragment)
    np.testing.assert_array_equal(joint[:n, :n], receptor)
    rest = np.r_[0:n, stop : len(joint)]
    np.testing.assert_array_equal(joint[np.ix_(rest, rest)], sugar)
    if joint[n:stop, stop:].any():
        raise ValueError("The additive null requires separate partners")
    edges = supports(exp.ids, receptor, exp.sites)
    edges["common_edges"] = edges["footprint"] & shared
    h_r, r = exp.solve(units["R"])
    h_rs, rs = exp.solve(units["RS"])
    np.testing.assert_allclose(fp.relaxed(units["RS"], n), h_rs, atol=mb.ATOL, rtol=0)
    rows = {}

    def compare(key, model, amount, count, mobile):
        # Embed the identical RF or patch matrix in the corresponding sugar graph.
        template = units["RSF" if mobile else "RS"]
        weights = template.contact_weights.copy()
        size = model.n_nodes
        weights[:size, :size] = model.contact_weights
        with_sugar = ir.weighted(source, template.atom_indices, law, weights)
        h_rf, rf = exp.solve(model)
        h_joint, rsf = exp.solve(with_sugar)
        increment = h_rf - h_r
        rows[key] = dict(
            edges=count,
            weight=amount / count,
            nominal=amount,
            relaxed=float(np.trace(increment) / 2),
            RF=rf,
            RSF=rsf,
            null=addition(exp, h_joint, h_rs + increment, rsf),
        )

    for name, links in dict(
        count=exp.counts, binary=(exp.counts > 0).astype(float), ca=fragment[:n, n:]
    ).items():

        def mobile(factor, cross=links):
            return ir.weighted(
                source,
                units["RF"].atom_indices,
                law,
                ir.cross_weights(fragment, cross, factor),
            )

        initial = units["RF"] if name == "ca" else mobile(1.0)
        factors = {"raw": 1.0} if name == "count" else scales(initial, links, rows[REF])
        if name != "count":
            factors["transferred"] = transferred[name]
        for match, factor in factors.items():
            key = name + "." + match
            if factor is None:
                rows[key] = dict(unavailable="outside the tested cross-weight range")
                continue
            compare(
                key,
                initial if factor == 1 else mobile(factor),
                float(links.sum()) * factor,
                int(np.count_nonzero(links)),
                True,
            )

    for name, support in edges.items():
        amounts = {"relaxed": rows[REF]["relaxed"]}
        if name == "footprint":
            amounts.update(
                unit=float(len(support)),
                nominal=rows[REF]["nominal"],
                transferred=transferred[name] * len(support),
            )
        for match, amount in amounts.items():
            model = ir.patch(
                source, law, nodes["R"], support, exp.ids, receptor, name, amount
            )
            compare(name + "." + match, model, amount, len(support), False)
    return dict(
        R=r,
        RS=rs,
        receptor_edges=int(receptor.sum() / 2),
        sugar_edges=int(sugar[:n, n:].sum()),
        fragment_sugar_edges=0,
        supports={k: [list(pair) for pair in sorted(v)] for k, v in edges.items()},
        rows=rows,
    )


def generate(path):
    import ackredit

    transferred = transfer_weights()
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("3PGF-R1 antibody resolution", context=versions) as capture,
        enm.attribution(),
    ):
        exp, mapping = prepare(path)
        receptor = fp.network(exp.source, exp.nodes, "R", 12).contact_weights
        shared = supports(exp.ids, receptor, exp.sites)["footprint"]
        results = {law: panel(exp, law, shared, transferred[law]) for law in RADII}
        credit_sources()
    return dict(
        sha256=mb.digest(path),
        prior_sha256={p.name: mb.digest(p) for p in PRIORS},
        atom_selection=HEAVY,
        structure_index=0,
        pbc=False,
        n_modes="all",
        radii={
            name: QuantityRecord.from_quantity(
                puw.quantity(value, "angstrom"),
                field="antibody." + name,
                unit="angstrom",
            ).to_dict()
            for name, value in {**RADII, "contact": ir.CONTACT}.items()
        },
        mapping=mapping,
        results=results,
        versions=versions,
        attribution=capture.attribution.to_dict(),
    )


def verify_mapping(mapping, base, sites, old):
    nodes, ids = mapping["nodes"], mapping["receptor"]
    if (
        set(nodes) != set("RFS")
        or [len(nodes[k]) for k in "RFS"] != [358, 436, 23]
        or nodes["R"] != base["receptor_ca_indices"]
        or ids != [*range(1, 166), *range(175, 368)]
        or mapping["pairs"]
        != [list(pair) for pair in combinations(sites["antibody"], 2)]
    ):
        raise ValueError("Changed receptor or partner axes")
    for k, axis in nodes.items():
        start, stop = base["source_atom_intervals"][k]
        if axis != sorted(set(axis)) or not start <= axis[0] <= axis[-1] < stop:
            raise ValueError("Invalid source index")
    pairs = mapping["contacts"]
    if (
        len(pairs) != 54
        or sorted({i for i, j, c in pairs}) != sites["antibody"]
        or len({j for i, j, c in pairs}) != 22
        or sorted({(i, j) for i, j, c in pairs}) != [(i, j) for i, j, c in pairs]
        or any(j not in nodes["F"] or type(c) is not int or c <= 0 for i, j, c in pairs)
        or [
            sum(c for i, j, c in pairs if j in chain)
            for chain in (nodes["F"][:222], nodes["F"][222:])
        ]
        != [339, 73]
    ):
        raise ValueError("Changed heavy or light chain contacts")
    excluded = mapping["network_neighbours"]
    if excluded != sorted(set(excluded)) or set(excluded) - set(ids):
        raise ValueError("Invalid contact positions")
    raw = np.asarray(ids)
    groups = anchors(raw, old, sites, excluded)
    if mapping["anchors"] != {
        k: [raw[g].tolist() for g in v] for k, v in groups.items()
    }:
        raise ValueError("Changed load positions")


def verify_credits(data):
    credits = data["attribution"]
    items = {i["id"] for i in credits["items"]}
    uses = credits["uses"]
    roles = {
        "doi:10.1038/nsmb.2002": "experimental_structures",
        "doi:10.1006/jmbi.2001.4695": "scientific_criterion",
        **{"doi:" + doi: role for doi, _, _, _, role, _ in interface_articles()},
        "doi:10.1016/S0006-3495(01)76033-X": "scientific_criterion",
        "doi:10.1063/1.3013558": "scientific_criterion",
        "doi:10.1088/1478-3975/ac50ba": "scientific_background",
        "ref:allomt:partner_mechanics:": "reference_implementation",
        "software:molsysmt:" + data["versions"]["molsysmt"]: "executed_software",
    }
    if (
        credits["context"] != data["versions"]
        or len(items) != len(roles)
        or items != {u["item_id"] for u in uses}
    ):
        raise ValueError("Changed attribution context")
    for key, role in roles.items():
        if not any(
            (u["item_id"].startswith(key) if key.endswith(":") else u["item_id"] == key)
            and role in u["roles"]
            for u in uses
        ):
            raise ValueError("Missing method credit")
    for doi, title, authors, year, role, context in interface_articles():
        article = next(i for i in credits["items"] if i["id"] == "doi:" + doi)
        if (article["title"], article["authors"], article["year"], article["doi"]) != (
            title,
            authors,
            year,
            doi,
        ) or not any(
            u["item_id"] == "doi:" + doi and u["context"] == context for u in uses
        ):
            raise ValueError("Changed interface comparison credit")


def verify_state(state, *baselines):
    values = np.array([*[state[k] for k in FIELDS], *state["pairs"]])
    if values.shape != (329,) or not np.isfinite(values).all() or values.min() <= 0:
        raise ValueError("Invalid variances")
    ir.close(state["interface"], np.mean(state["pairs"]), "local mean")
    for field in LOADS:
        ir.close(state[field], state["intact"][field], "intact response")
    for base in baselines:
        upper = [*[base[k] for k in FIELDS], *base["pairs"]]
        if np.max(values - upper) > mb.ATOL:
            raise ValueError("Variance increased after adding springs")


def verify_row(key, row, cell, cross, ref):
    name, match = key.split(".")
    if "unavailable" in row:
        if (
            name not in ("binary", "ca")
            or match != "relaxed"
            or row != dict(unavailable="outside the tested cross-weight range")
        ):
            raise ValueError("Invalid unavailable arm")
        return
    mobile = name in ir.MOBILE
    count = (cross if name == "ca" else 54) if mobile else len(cell["supports"][name])
    if (
        row["edges"] != count
        or count <= 0
        or not (0 < row["relaxed"] <= row["nominal"] + mb.ATOL and row["weight"] > 0)
    ):
        raise ValueError("Invalid edge count or budget")
    ir.close(row["weight"] * count, row["nominal"], "nominal amount")
    if match in ("raw", "nominal"):
        ir.close(row["nominal"], 412, "nominal target")
    if match == "unit":
        ir.close(row["weight"], 1, "unit weight")
    if match == "relaxed":
        ir.close(row["relaxed"], ref["relaxed"], "effective target")
        if mobile and row["weight"] > 64:
            raise ValueError("Outside matched range")
    if not mobile:
        ir.close(row["nominal"], row["relaxed"], "internal increment")
    verify_state(row["RF"], cell["R"])
    verify_state(row["RSF"], cell["RS"], row["RF"])
    null = row["null"]
    for field in ["operator_error", "pair_error"]:
        if not 0 <= null[field] <= mb.ATOL:
            raise ValueError("Additive operator or pair mismatch")
    for field in FIELDS:
        ir.close(null["predicted"][field], row["RSF"][field], "additive prediction")


def verify(data):
    """Recompute statistics and check the archived controls without loading the CIF."""
    base, sites, old = prior()
    if (
        data["sha256"] != mb.SOURCE
        or data["prior_sha256"] != {p.name: mb.digest(p) for p in PRIORS}
        or data["atom_selection"] != HEAVY
        or data["structure_index"] != 0
        or data["pbc"] is not False
        or data["n_modes"] != "all"
        or set(data["results"]) != set(RADII)
    ):
        raise ValueError("Unexpected inputs or design")
    for name, value in {**RADII, "contact": ir.CONTACT}.items():
        q = QuantityRecord.from_dict(data["radii"][name]).to_quantity(
            field="antibody." + name, unit="angstrom", dimensionality={"[L]": 1}
        )
        if puw.get_value(q, to_unit="angstrom") != value:
            raise ValueError("Changed radius")
    verify_credits(data)
    verify_mapping(data["mapping"], base, sites, old)
    transferred = transfer_weights()
    patches = fp.patches(sites, [])
    patches["footprint"] = patches.pop("atomic")
    del patches["network"]
    reference = data["results"]["anm12"]["supports"]
    expected = {
        REF,
        *[a + "." + m for a in ARMS for m in MATCHES],
        *[a + ".relaxed" for a in ("common_edges", "exclusive", *CONTROLS)],
    }
    for run in old["runs"]:
        law = "anm" + str(run["cutoff_angstrom"])
        cell = data["results"][law]
        rows = cell["rows"]
        if (
            set(rows) != expected
            or cell["receptor_edges"] != run["receptor_edges"]
            or cell["sugar_edges"] != run["cross_edges"]["RS"]
            or cell["fragment_sugar_edges"] != 0
        ):
            raise ValueError("Incomplete panel or unexpected cross edges")
        supports = cell["supports"]
        if (
            set(supports) != {*patches, "common_edges"}
            or supports["common_edges"] != reference["footprint"]
        ):
            raise ValueError("Changed common edges")
        for name, positions in patches.items():
            edges = supports[name]
            if (
                edges != sorted(edges)
                or len(edges) != len(set(map(tuple, edges)))
                or any(
                    a >= b or a not in positions or b not in positions for a, b in edges
                )
                or set(map(tuple, reference[name])) - set(map(tuple, edges))
            ):
                raise ValueError("Changed patch edges")
        if supports["exclusive"] != [e for e in supports["footprint"] if 330 not in e]:
            raise ValueError("Wrong shared-position control")
        verify_state(cell["R"])
        verify_state(cell["RS"], cell["R"])
        for key, row in rows.items():
            verify_row(key, row, cell, run["cross_edges"]["RF"], rows[REF])
        for name, weight in transferred[law].items():
            ir.close(
                rows[name + ".transferred"]["weight"], weight, "transferred weight"
            )
        for key, previous in run["variance"].items():
            state = cell[key] if key in fp.BASES else rows["ca.unit"][key]
            for field, value in previous.items():
                ir.close(state[field], value, "previous Cα result")


def effects(cell, row, field):
    d0 = row["RF"][field] - cell["R"][field]
    d1 = row["RSF"][field] - cell["RS"][field]
    return dict(
        D0=d0,
        D1=d1,
        cycle=d1 - d0,
        without_percent=100 * d0 / cell["R"][field],
        with_percent=100 * d1 / cell["RS"][field],
    )


def summarize(data, law="anm12", field="domains"):
    cell = data["results"][law]
    rows = cell["rows"]
    ref = rows[REF]
    goal = effects(cell, ref, field)
    results = {}
    for name, row in {**rows, "delete": {"RF": cell["R"], "RSF": cell["RS"]}}.items():
        if "unavailable" in row:
            results[name] = row
            continue
        stats = effects(cell, row, field)
        for condition, base, arm in [("without", "R", "RF"), ("with", "RS", "RSF")]:
            key = condition + "_percent"
            stats[condition + "_gap_points"] = abs(stats[key] - goal[key])
            if field == "interface":
                diff = np.subtract(row[arm]["pairs"], ref[arm]["pairs"])
                stats[condition + "_pair_rms_percent"] = float(
                    100 * np.sqrt(np.mean(diff**2)) / cell[base][field]
                )
        results[name] = stats
    if field == "interface":
        site = np.unique(data["mapping"]["pairs"])
        for key, base, arm in [("without", "R", "RF"), ("with", "RS", "RSF")]:
            values = {
                name: row[arm]["pairs"] for name, row in rows.items() if arm in row
            }
            ranges = ir.omission_ranges({"B": cell[base]["pairs"], **values}, site)
            for name, interval in ranges.items():
                results[name][key + "_omissions"] = interval
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--measure", type=Path)
    mode.add_argument("--check", type=Path)
    mode.add_argument("--bibliography", type=Path)
    parser.add_argument("--law", choices=RADII)
    parser.add_argument("--field", choices=FIELDS)
    args = parser.parse_args()
    if (args.field or args.law) and not args.check:
        parser.error("Use --law and --field with --check")
    data = (
        generate(args.measure)
        if args.measure
        else json.loads((args.check or args.bibliography).read_text())
    )
    verify(data)
    if args.bibliography:
        print(ir.bibliography(data))
    else:
        if args.check:
            data = summarize(data, args.law or "anm12", args.field or "domains")
        print(json.dumps(data, indent=2, allow_nan=False))
