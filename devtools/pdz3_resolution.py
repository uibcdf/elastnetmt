"""Compare peptide resolution on the four deposited PDZ3–T-2F variants."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import molsysmt as msm
import numpy as np
from pyunitwizard.record import QuantityRecord

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

from . import pdz3_contact_comparison as contacts
from . import pdz3_partner_check as reference
from .ligand_resolution import MATCHES, interface_scale
from .mbp_observations import neighbors
from .mbp_partner import digest

PRIOR = contacts._BASELINE.with_name("2026-12-26-pdz3-contacts.json")
CODES = reference._T2F
TEMPLATE = "5HF1"
PANELS = ("shared", "observed", "prepared")
LAWS = ("ca", "heavy_count", "uniform75")
MOBILE = ("heavy", "backbone", "alpha")
PATCHES = ("footprint", "all_pairs")
ATOL = reference._ATOL
RADII = {"primary": 7.8, "uniform75": 7.5, "site": 4.5, "heavy_count": 4.5}
# Use the original PDZ3 declarations so that a shared session can credit both studies.
ARTICLES = (
    (*reference._ARTICLES[0], "mobile peptide and relaxed PDZ3 reduction"),
    (*reference._ARTICLES[1], "four deposited PDZ3 T-2F complexes"),
    (
        "10.3389/fmolb.2021.733148",
        "Ligand Binding Introduces Significant Allosteric Shifts in the Locations of Protein Fluctuations",
        ["Kumar, Ambuj", "Jernigan, Robert L."],
        2021,
        "scientific_criterion",
        "uniform75 bound-coordinate deletion control",
    ),
    (
        "10.1371/journal.pcbi.1004678",
        "Structure-Based Statistical Mechanical Model Accounts for the Causality and Energetics of Allosteric Communication",
        ["Guarnera, Enrico", "Berezovsky, Igor N."],
        2016,
        "scientific_background",
        "all_pairs scalar restraints within the binding site",
    ),
)


def credit_panel():
    """Credit the completed panel in addition to the operators' own references."""
    import ackredit

    for doi, title, authors, year, role, method in ARTICLES:
        with ackredit.scope(method):
            key = f"doi:{doi}"
            ackredit.register_item(
                id=key, type="article", title=title, doi=doi, authors=authors, year=year
            )
            context = {"method": method}
            if role == "experimental_structures":
                context["pdb"] = list(CODES)
            else:
                context["implementation"] = "adaptation"
            ackredit.track_item(key, roles=[role], context=context)


def design():
    return dict(
        prior_sha256=digest(PRIOR),
        source_sha256=digest(contacts._BASELINE),
        template=TEMPLATE,
        structure_index=0,
        pbc=False,
        n_modes="all",
        receptor_pair=[330, 372],
        variant_order=list(CODES),
        absolute_tolerance=ATOL,
        radii={
            name: QuantityRecord.from_quantity(
                puw.quantity(value, "angstrom"), field="pdz3." + name, unit="angstrom"
            ).to_dict()
            for name, value in RADII.items()
        },
    )


def atom_sets(source, receptor, peptide, skipped):
    """Map the retained atoms in source order and find the site on this pose."""
    ids = list(
        map(int, msm.get(source, element="atom", selection=receptor, group_id=True))
    )
    keys = reference._node_map(source, peptide)
    groups = {}
    for (number, name), atom in keys.items():
        groups.setdefault(str(number), {})[str(name)] = int(atom)
    heavy = np.setdiff1d(msm.select(source, selection=contacts._HEAVY), skipped)
    pairs, _ = neighbors(source, heavy, np.asarray(peptide), RADII["site"])
    touched = msm.get(
        source, element="atom", selection=np.unique(pairs[:, 0]), group_id=True
    )
    return dict(
        residues=ids, peptide=groups, site=sorted(set(ids) & set(map(int, touched)))
    )


def selections(groups):
    """Demand one complete backbone per included residue. Keep terminal OXT in heavy."""
    backbone = ("N", "CA", "C", "O")
    if any(not set(backbone) <= atoms.keys() for atoms in groups.values()):
        raise ValueError("Incomplete peptide backbone")
    return {
        "heavy": sorted(i for atoms in groups.values() for i in atoms.values()),
        "backbone": sorted(atoms[k] for atoms in groups.values() for k in backbone),
        "alpha": sorted(atoms["CA"] for atoms in groups.values()),
    }


def network(source, nodes, cutoff, spring=1.0):
    model = enm.GaussianNetworkModel(
        source,
        selection=f"atom_index in {nodes.tolist()}",
        pbc=False,
        cutoff=f"{cutoff} angstrom" if cutoff else "all",
        spring=spring,
    )
    np.testing.assert_array_equal(model.atom_indices, nodes)
    return model


def weighted(source, nodes, weights):
    def spring(distances, pairs):
        i, j = np.searchsorted(nodes, pairs).T
        return weights[i, j]

    model = network(source, nodes, None, spring)
    np.testing.assert_array_equal(model.contact_weights, weights)
    return model


def balanced_response(matrix, pair):
    """Ground one node to solve a zero-sum load independently of the spectrum."""
    load = np.zeros(len(matrix))
    load[list(pair)] = [1.0, -1.0]
    return float(load[:-1] @ np.linalg.solve(matrix[:-1, :-1], load[:-1]))


def measure(model, bare, pair, base, operators, key):
    """Check every receptor pair and keep the selected response in reduced units."""
    n = len(bare)
    full = model.get_force_constant_matrix()
    mobile = len(full) > n
    axis = np.arange(n)
    kept = model.reduce(axis, environment_motion="relaxed") if mobile else model
    matrix = kept.get_force_constant_matrix()
    response = kept.get_relative_fluctuations()
    projection = model.get_relative_fluctuations(nodes=axis) if mobile else response
    if operators is not None:
        operators[key] = matrix
    return dict(
        C=float(response[pair]),
        D=float(response[pair] - bare[pair]),
        balanced=balanced_response(full, pair),
        max_increase=float(np.max(response - bare)),
        projection_error=float(np.max(np.abs(response - projection))),
        relaxed=float(np.trace(matrix - base) / 2),
    )


def compare(source, receptor, mapping, skipped, law, operators):
    nodes = np.asarray(receptor)
    n = len(nodes)
    ids = mapping["residues"]
    pair = (ids.index(330), ids.index(372))
    site = np.asarray([ids.index(i) for i in mapping["site"]])
    radius = RADII["uniform75" if law == "uniform75" else "primary"]
    if law == "heavy_count":
        atoms = contacts._HEAVY
        if skipped:
            atoms += f" and atom_index not in {skipped}"
        spring = enm.AtomicContactSpring(
            selection=atoms, cutoff=puw.quantity(RADII["heavy_count"], "angstrom")
        )
        isolated = network(source, nodes, None, spring)
    else:
        isolated = network(source, nodes, radius)
    base = isolated.get_force_constant_matrix()
    bare = isolated.get_relative_fluctuations()
    weights = isolated.contact_weights
    if operators is not None:
        operators["B"] = base
    options = {}
    for name, atoms in selections(mapping["peptide"]).items():
        # All four input axes and the prepared axes put chain A before B.
        both = np.concatenate((nodes, atoms))
        unit = network(source, both, radius)
        w = unit.contact_weights.copy()
        w[:n, :n] = weights
        cross = int(w[:n, n:].sum())
        if cross == 0:
            raise ValueError("Uncoupled peptide")
        factors = {"unit": 1.0}
        if name != "heavy":
            target = options["heavy"]["rows"]["unit"]
            factors.update(
                nominal=target["nominal"] / cross,
                relaxed=interface_scale(
                    unit.get_force_constant_matrix(), n, target["relaxed"], components=1
                ),
            )
        rows = {}
        for match, factor in factors.items():
            scaled = w.copy()
            scaled[:n, n:] *= factor
            scaled[n:, :n] *= factor
            model = (
                unit
                if law != "heavy_count" and match == "unit"
                else weighted(source, both, scaled)
            )
            np.testing.assert_array_equal(model.contact_weights[:n, :n], weights)
            row = measure(model, bare, pair, base, operators, f"{name}.{match}")
            rows[match] = dict(row, weight=factor, nominal=float(scaled[:n, n:].sum()))
        options[name] = dict(
            cross_edges=cross, internal_edges=int(w[n:, n:].sum() // 2), rows=rows
        )

    target = options["heavy"]["rows"]["unit"]
    for name in PATCHES:
        mask = np.zeros_like(weights, dtype=bool)
        mask[np.ix_(site, site)] = True
        np.fill_diagonal(mask, False)
        if name == "footprint":
            mask &= weights > 0
        count = int(mask.sum() // 2)
        if count == 0:
            raise ValueError("Empty binding-site support")
        rows = {}
        for match in MATCHES:
            amount = count if match == "unit" else target[match]
            extra = amount / count
            expected = weights + extra * mask
            if name == "footprint" and law != "heavy_count":
                spring = enm.FootprintSpring(
                    atom_indices=nodes[site], added_weight=amount
                )
                model = network(source, nodes, radius, spring)
                np.testing.assert_allclose(
                    model.contact_weights, expected, rtol=0, atol=ATOL
                )
            else:
                model = weighted(source, nodes, expected)
            row = measure(model, bare, pair, base, operators, f"{name}.{match}")
            rows[match] = dict(row, weight=extra, nominal=amount)
        options[name] = dict(reinforced_edges=count, rows=rows)
    return dict(
        B=float(bare[pair]),
        balanced=balanced_response(base, pair),
        edges=int(np.count_nonzero(weights) // 2),
        stiffness=float(np.trace(base) / 2),
        options=options,
    )


def site_edges(base, ids, site, *, existing=True):
    """Return unordered residue pairs on the specified receptor support."""
    index = {residue: i for i, residue in enumerate(ids)}
    return {
        (i, j)
        for i, j in combinations(sorted(site), 2)
        if not existing or base[index[i], index[j]] < 0
    }


def increment(ids, edges, amount):
    """Reconstruct the added Laplacian directly from undirected pairs."""
    if not edges:
        raise ValueError("No shared site edges")
    incidence = np.zeros((len(edges), len(ids)))
    for row, (a, b) in enumerate(sorted(edges)):
        incidence[row, ids.index(a)] = 1
        incidence[row, ids.index(b)] = -1
    return (amount / len(edges)) * (incidence.T @ incidence)


def support_controls(results, deposited, prepared):
    """Separate the effects of site membership and weight per available edge."""
    ids = results["shared"][TEMPLATE]["mapping"]["residues"]
    pair = (ids.index(330), ids.index(372))
    sites = {k: set(v["mapping"]["site"]) for k, v in results["shared"].items()}
    common = set.intersection(*sites.values())
    union = set.union(*sites.values())
    supports = {
        code: site_edges(prepared[code]["B"], ids, sites[TEMPLATE]) for code in CODES
    }
    fixed = set.intersection(*supports.values())
    rows = {}
    for code in CODES:
        cell = results["prepared"][code]["laws"]["heavy_count"]
        base = prepared[code]["B"]
        frozen = {}
        for match, row in cell["options"]["footprint"]["rows"].items():
            actual = increment(ids, supports[code], row["nominal"])
            np.testing.assert_allclose(
                base + actual, prepared[code][f"footprint.{match}"], rtol=0, atol=ATOL
            )
            close(
                balanced_response(base + actual, pair), row["C"], "prepared footprint"
            )
            if match != "unit":
                delta = increment(ids, fixed, row["nominal"])
                frozen[match] = balanced_response(base + delta, pair)

        cell = results["shared"][code]["laws"]["ca"]
        base = deposited[code]["B"]
        locations = {}
        for name in PATCHES:
            row = cell["options"][name]["rows"]["relaxed"]
            locations[name] = {}
            for key, site in (
                ("own", sites[code]),
                ("intersection", common),
                ("union", union),
            ):
                edges = site_edges(base, ids, site, existing=name == "footprint")
                delta = increment(ids, edges, row["relaxed"])
                c = balanced_response(base + delta, pair)
                if key == "own":
                    close(c, row["C"], "deposited site")
                else:
                    locations[name][key] = dict(edges=len(edges), C=c)
        rows[code] = dict(
            prepared_edges=[list(edge) for edge in sorted(supports[code])],
            fixed_edges_C=frozen,
            fixed_sites=locations,
        )
    return rows


def generate(directory):
    import ackredit

    prior = json.loads(PRIOR.read_text())
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    results = {panel: {} for panel in PANELS}
    operators = {law: {} for law in LAWS}
    deposited = {}
    with (
        ackredit.capture("PDZ3-R1 peptide resolution", context=versions) as capture,
        enm.attribution(),
    ):
        sources, maps = contacts._load(
            directory, json.loads(contacts._BASELINE.read_text())
        )
        if maps != prior["node_maps_receptor_then_peptide"]:
            raise ValueError("Changed deposited maps")
        for panel in PANELS:
            for code in CODES:
                if panel == "prepared":
                    source, receipt = contacts._prepare(
                        sources[TEMPLATE], maps[TEMPLATE], TEMPLATE, code
                    )
                    if (
                        source is None
                        or receipt != prior["common_backbone"]["preparation"][code]
                    ):
                        raise ValueError(
                            f"Incomplete or changed preparation for {code}"
                        )
                    receptor, peptide = receipt["shared"]
                    skipped = []
                else:
                    source = sources[code]
                    receptor, peptide = maps[code][panel]
                    skipped = maps[code]["skipped_atom_indices"]
                mapping = atom_sets(source, receptor, peptide, skipped)
                if panel == "prepared":
                    mapping["site"] = results["shared"][TEMPLATE]["mapping"]["site"]
                laws = {}
                for law in LAWS:
                    saved = None
                    if panel == "prepared":
                        saved = operators[law][code] = {}
                    elif panel == "shared" and law == "ca":
                        saved = deposited[code] = {}
                    laws[law] = compare(source, receptor, mapping, skipped, law, saved)
                results[panel][code] = dict(mapping=mapping, laws=laws)
        controls = support_controls(results, deposited, operators["heavy_count"])
        credit_panel()
    cycles = {
        law: {
            key: float(np.max(np.abs(cycle(rows[code][key] for code in CODES))))
            for key in rows[TEMPLATE]
        }
        for law, rows in operators.items()
    }
    return dict(
        design=design(),
        versions=versions,
        results=results,
        support_controls=controls,
        prepared_max_abs_stiffness_cycle=cycles,
        attribution=capture.attribution.to_dict(),
    )


def cycle(values):
    wt, first, second, double = values
    return double - first - second + wt


def measurements(cell):
    for name, option in cell["options"].items():
        for match, row in option["rows"].items():
            yield f"{name}.{match}", row


def close(a, b, label):
    if not np.isfinite(a) or not np.isfinite(b) or abs(a - b) > ATOL:
        raise ValueError(f"Inconsistent {label}")


def check_cell(cell, site_size, baseline):
    b = cell["B"]
    close(b, cell["balanced"], "isolated response")
    options = cell["options"]
    if b <= 0 or set(options) != {*MOBILE, *PATCHES}:
        raise ValueError("Incomplete peptide comparison")
    target = options["heavy"]["rows"]["unit"]
    if baseline is not None:
        close(b, baseline["B"], "P1 receptor")
        close(target["C"], baseline["C"], "P1 complex")
        close(cell["stiffness"], baseline["total_stiffness"], "P1 stiffness")
        close(cell["edges"], baseline["edges"], "P1 edges")
    pairs = site_size * (site_size - 1) // 2
    if options["all_pairs"]["reinforced_edges"] != pairs:
        raise ValueError("Changed binding-site support")
    if not 0 < options["footprint"]["reinforced_edges"] <= pairs:
        raise ValueError("Invalid footprint support")
    for name, option in options.items():
        expected = {"unit"} if name == "heavy" else set(MATCHES)
        if set(option["rows"]) != expected:
            raise ValueError("Missing matching control")
        local = name in PATCHES
        edges = option["reinforced_edges" if local else "cross_edges"]
        if edges <= 0 or (not local and option["internal_edges"] <= 0):
            raise ValueError("Invalid peptide graph")
        for match, row in option["rows"].items():
            close(row["nominal"], edges * row["weight"], "spring sum")
            if match == "unit":
                close(row["weight"], 1.0, "unit weight")
            else:
                close(row[match], target[match], "matched stiffness")
            if local:
                close(row["relaxed"], row["nominal"], "site increment")
            elif not (
                0 < row["weight"] <= 64
                and 0 < row["relaxed"] <= row["nominal"] / 2 + ATOL
            ):
                raise ValueError("Invalid mobile stiffness")
            close(row["D"], row["C"] - b, "signed effect")
            close(row["C"], row["balanced"], "balanced load")
            close(row["max_increase"], 0.0, "monotonicity")
            close(row["projection_error"], 0.0, "full projection")
            if row["D"] > ATOL or row["C"] <= 0:
                raise ValueError("Invalid receptor response")


def check_credits(data):
    credit = data["attribution"]
    items = {item["id"]: item for item in credit["items"]}
    uses = credit["uses"]
    if credit["context"] != data["versions"] or set(items) != {
        u["item_id"] for u in uses
    }:
        raise ValueError("Changed attribution context")
    for doi, title, authors, year, role, method in ARTICLES:
        key = f"doi:{doi}"
        item = items.get(key)
        if not item or (item["doi"], item["title"], item["authors"], item["year"]) != (
            doi,
            title,
            authors,
            year,
        ):
            raise ValueError("Incomplete article metadata")
        if not any(
            u["item_id"] == key
            and role in u["roles"]
            and u["context"].get("method") == method
            and (
                u["context"].get("pdb") == list(CODES)
                if role == "experimental_structures"
                else u["context"].get("implementation") == "adaptation"
            )
            for u in uses
        ):
            raise ValueError("Missing study attribution")
    for key, role in [
        ("doi:10.1016/S1359-0278(97)00024-2", "scientific_criterion"),
        ("doi:10.1063/1.3013558", "scientific_criterion"),
        ("doi:10.1088/1478-3975/ac50ba", "scientific_background"),
        ("ref:allomt:partner_mechanics:", "reference_implementation"),
    ]:
        if not any(u["item_id"].startswith(key) and role in u["roles"] for u in uses):
            raise ValueError("Missing operator attribution")


def check_support(data, template):
    """Predict the prepared footprint cycles from its edge sets and increments."""
    controls = data["support_controls"]
    if set(controls) != set(CODES):
        raise ValueError("Missing support controls")
    ids = template["residues"]
    edges = {}
    sites = [
        set(entry["mapping"]["site"]) for entry in data["results"]["shared"].values()
    ]
    shared_sites = {
        "intersection": set.intersection(*sites),
        "union": set.union(*sites),
    }
    for code, control in controls.items():
        cell = data["results"]["prepared"][code]["laws"]["heavy_count"]
        footprint = cell["options"]["footprint"]
        edges[code] = {tuple(edge) for edge in control["prepared_edges"]}
        if (
            len(edges[code]) != footprint["reinforced_edges"]
            or len(edges[code]) != len(control["prepared_edges"])
            or any(a >= b or {a, b} - set(template["site"]) for a, b in edges[code])
            or set(control["fixed_edges_C"]) != {"nominal", "relaxed"}
        ):
            raise ValueError("Changed prepared edges")
        for c in control["fixed_edges_C"].values():
            if not 0 < c <= cell["B"] + ATOL:
                raise ValueError("Invalid common-edge response")
        cell = data["results"]["shared"][code]["laws"]["ca"]
        for name in PATCHES:
            probes = control["fixed_sites"][name]
            if set(probes) != set(shared_sites):
                raise ValueError("Missing common-site comparison")
            for key, row in probes.items():
                n = len(shared_sites[key])
                maximum = n * (n - 1) // 2
                if (
                    not 0 < row["edges"] <= maximum
                    or not 0 < row["C"] <= cell["B"] + ATOL
                ):
                    raise ValueError("Invalid common-site comparison")
                if name == "all_pairs" and row["edges"] != maximum:
                    raise ValueError("Missing site pairs")
                if shared_sites[key] == set(
                    data["results"]["shared"][code]["mapping"]["site"]
                ):
                    close(
                        row["C"],
                        cell["options"][name]["rows"]["relaxed"]["C"],
                        "same site",
                    )
    fixed = set.intersection(*edges.values())
    predicted = {}
    for match in MATCHES:
        frozen, additions = [], []
        for code in CODES:
            cell = data["results"]["prepared"][code]["laws"]["heavy_count"]
            amount = cell["options"]["footprint"]["rows"][match]["nominal"]
            additions.append(increment(ids, edges[code], amount))
            if match != "unit":
                frozen.append(increment(ids, fixed, amount))
        if frozen:
            close(np.max(np.abs(cycle(frozen))), 0, "common-edge stiffness cycle")
        predicted[f"footprint.{match}"] = float(np.max(np.abs(cycle(additions))))
    return predicted


def verify(data):
    """Validate the saved comparisons without reading structures or solving a network."""
    settings = data["design"].copy()
    radii = settings.pop("radii")
    expected_design = design()
    if set(radii) != set(expected_design.pop("radii")):
        raise ValueError("Changed cutoff definitions")
    for name, value in radii.items():
        distance = QuantityRecord.from_dict(value).to_quantity(
            field="pdz3." + name, unit="angstrom", dimensionality={"[L]": 1}
        )
        if puw.get_value(distance, to_unit="angstrom") != RADII[name]:
            raise ValueError("Changed cutoff")
    if settings != expected_design or set(data["results"]) != set(PANELS):
        raise ValueError("Changed design or sources")
    check_credits(data)
    prior = json.loads(PRIOR.read_text())
    prepared = prior["common_backbone"]
    shared = data["results"]["shared"][TEMPLATE]["mapping"]
    for panel, entries in data["results"].items():
        if set(entries) != set(CODES):
            raise ValueError("Incomplete mutation cycle")
        for code, entry in entries.items():
            mapping = entry["mapping"]
            if panel == "prepared":
                axes = prepared["preparation"][code]["shared"]
                expected = prepared["results"][code]
                if mapping["site"] != shared["site"]:
                    raise ValueError("Changed prepared site")
            else:
                axes = prior["node_maps_receptor_then_peptide"][code][panel]
                expected = prior["results"][panel][code]
            residues = mapping["residues"]
            site = mapping["site"]
            peptide = mapping["peptide"]
            if (
                len(residues) != len(axes[0])
                or len(set(residues)) != len(residues)
                or set(site) - set(residues)
                or site != sorted(set(site))
                or selections(peptide)["heavy"] != axes[1]
                or set(entry["laws"]) != set(LAWS)
            ):
                raise ValueError("Changed node mapping")
            if panel != "observed" and (
                residues != shared["residues"]
                or {k: set(v) for k, v in peptide.items()}
                != {k: set(v) for k, v in shared["peptide"].items()}
            ):
                raise ValueError("Inconsistent shared axis")
            for law, cell in entry["laws"].items():
                check_cell(cell, len(site), expected.get(law))

    residuals = data["prepared_max_abs_stiffness_cycle"]
    predicted = check_support(data, shared)
    if set(residuals) != set(LAWS):
        raise ValueError("Incomplete stiffness cycles")
    for law in LAWS:
        template = data["results"]["shared"][TEMPLATE]["laws"][law]
        targets = dict(measurements(template))
        if set(residuals[law]) != {"B", *targets}:
            raise ValueError("Missing operator")
        for key, error in residuals[law].items():
            target = predicted.get(key, 0.0) if law == "heavy_count" else 0.0
            close(error, target, "stiffness cycle")
        for code, entry in data["results"]["prepared"].items():
            if law == "heavy_count" and code != TEMPLATE:
                continue
            cell = entry["laws"][law]
            close(cell["B"], template["B"], "template receptor")
            for key, row in measurements(cell):
                close(row["C"], targets[key]["C"], "template complex")


def summarize(data, panel="shared", law="ca"):
    """Leave the four signed effects visible when interpreting cycle agreement."""
    cells = [data["results"][panel][code]["laws"][law] for code in CODES]
    b = np.asarray([cell["B"] for cell in cells])
    rows = [dict(measurements(cell)) for cell in cells]
    ref = np.asarray([r["heavy.unit"]["D"] for r in rows])
    summary = {}
    for key in ("deletion", *rows[0]):
        effect = (
            np.zeros(4)
            if key == "deletion"
            else np.asarray([r[key]["D"] for r in rows])
        )
        summary[key] = dict(
            D=effect.tolist(),
            cycle_C=cycle(b + effect),
            cycle_D=cycle(effect),
            cycle_error=abs(cycle(effect) - cycle(ref)),
            max_variant_error=float(np.max(np.abs(effect - ref))),
        )
    result = dict(
        variant_order=list(CODES), B=b.tolist(), cycle_B=cycle(b), options=summary
    )
    controls = [data["support_controls"][code] for code in CODES]
    if (panel, law) == ("shared", "ca"):
        result["fixed_site_cycles_D"] = {
            f"{name}.{site}": cycle(
                [c["fixed_sites"][name][site]["C"] for c in controls] - b
            )
            for name in PATCHES
            for site in ("intersection", "union")
        }
    if (panel, law) == ("prepared", "heavy_count"):
        result["fixed_edge_cycles_D"] = {
            match: cycle([c["fixed_edges_C"][match] for c in controls] - b)
            for match in ("nominal", "relaxed")
        }
    return result


def bibliography(data):
    """Render stored credits without observing a new calculation."""
    import ackredit

    return ackredit.Attribution.from_dict(data["attribution"]).report(format="bibtex")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--measure", type=Path, help="Directory containing the four T-2F PDBs"
    )
    mode.add_argument("--check", type=Path, help="Saved PDZ3-R1 JSON")
    mode.add_argument(
        "--bibliography", type=Path, help="Export BibTeX from the saved JSON"
    )
    parser.add_argument("--panel", choices=PANELS)
    parser.add_argument("--law", choices=LAWS)
    args = parser.parse_args()
    if not args.check and (args.panel or args.law):
        parser.error("Select a panel or receptor law with --check.")
    record = (
        generate(args.measure)
        if args.measure
        else json.loads((args.check or args.bibliography).read_text())
    )
    verify(record)
    if args.bibliography:
        print(bibliography(record))
    else:
        if args.check:
            record = summarize(record, args.panel or "shared", args.law or "ca")
        print(json.dumps(record, indent=2, allow_nan=False))
