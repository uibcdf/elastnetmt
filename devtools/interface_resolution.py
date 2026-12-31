"""Compare mobile and local representations of the 1TCD interface on both copies."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import molsysmt as msm
import numpy as np
from pyunitwizard.record import QuantityRecord

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record
from examples.subsystem_prs_1tcd import _NODES, _PROTEIN

from .ligand_resolution import interface_scale
from .mbp_observations import neighbors
from .mbp_partner import coordinates, digest

PRIOR = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-26-gnm-partner.json"
)
HEAVY = f'({_PROTEIN}) and atom_type != "H" and atom_type != "D"'
RADII = {"anm12": 12.0, "anm14": 14.0, "gnm75": 7.5, "gnm10": 10.0}
CONTACT = 4.5
ATOL = 1e-8
MOBILE = ("count", "binary", "ca")
SITES = ("footprint", "common_site", "common_edges")
ARTICLES = (
    (
        "10.1006/jmbi.1998.2094",
        "Differences in the intersubunit contacts in triosephosphate isomerase from two closely related pathogenic trypanosomes",
        [
            "Maldonado, E.",
            "Soriano-García, M.",
            "Moreno, A.",
            "Cabrera, N.",
            "Garza-Ramos, G.",
            "de Gómez-Puyou, M.",
            "Gómez-Puyou, A.",
            "Perez-Montfort, R.",
        ],
        1998,
        "experimental_structures",
        {"pdb": "1TCD"},
    ),
    (
        "10.1186/1472-6807-10-26",
        "Comparing interfacial dynamics in protein-protein complexes: an elastic network approach",
        ["Zen, Andrea", "Micheletti, Cristian", "Keskin, Ozlem", "Nussinov, Ruth"],
        2010,
        "scientific_background",
        {
            "method": "compare bound and isolated copies at the same geometry",
            "implementation": "adaptation",
        },
    ),
)


def credit_sources():
    import ackredit

    with ackredit.scope("1TCD interface comparison"):
        for doi, title, authors, year, role, context in ARTICLES:
            key = "doi:" + doi
            ackredit.register_item(
                id=key, type="article", title=title, authors=authors, year=year, doi=doi
            )
            ackredit.track_item(key, roles=[role], context=context)
        record("1TCD contact mapping", [f"molsysmt:{msm.__version__}"])


def network(source, nodes, law, spring=1.0, *, all_pairs=False):
    cls = (
        enm.AnisotropicNetworkModel
        if law.startswith("anm")
        else enm.GaussianNetworkModel
    )
    cutoff = "all" if all_pairs else puw.quantity(RADII[law], "angstrom")
    model = cls(
        source,
        selection=f"atom_index in {nodes.tolist()}",
        cutoff=cutoff,
        spring=spring,
        pbc=False,
        engine="vectorized",
    )
    np.testing.assert_array_equal(model.atom_indices, nodes)
    return model


def weighted(source, nodes, law, weights):
    def spring(distances, pairs):
        i, j = np.searchsorted(nodes, pairs).T
        return weights[i, j]

    model = network(source, nodes, law, spring, all_pairs=True)
    np.testing.assert_array_equal(model.contact_weights, weights)
    return model


def selections(source):
    nodes, atoms, ids, names = {}, {}, {}, {}
    for ch in "AB":
        chain = f' and chain_id == "{ch}"'
        nodes[ch] = np.asarray(msm.select(source, selection=_NODES + chain))
        atoms[ch] = np.asarray(msm.select(source, selection=HEAVY + chain))
        numbers, labels = msm.get(
            source, element="atom", selection=nodes[ch], group_id=True, group_name=True
        )
        ids[ch] = list(map(int, numbers))
        names[ch] = dict(zip(ids[ch], labels, strict=True))
    if any(
        names["B"][k] != names["A"][k] for k in names["A"].keys() & names["B"].keys()
    ):
        raise ValueError("Incompatible subunit sequences")
    return nodes, atoms, ids


def inputs(source):
    """Rebuild contacts and source atom axes after an actual chain ID exchange."""
    if msm.get(source, element="atom", selection=_PROTEIN, alternate_location=True):
        raise ValueError("Unexpected alternate locations")
    nodes, atoms, ids = selections(source)
    combined = np.concatenate([nodes["A"], nodes["B"]])
    np.testing.assert_array_equal(combined, msm.select(source, selection=_NODES))
    spring = enm.AtomicContactSpring(
        cutoff=puw.quantity(CONTACT, "angstrom"), selection=HEAVY
    )
    atomic = network(source, combined, "gnm75", spring, all_pairs=True)
    n = len(nodes["A"])
    counts = -atomic.get_force_constant_matrix()[:n, n:]
    other = msm.copy(source)
    labels = msm.get(source, element="chain", chain_id=True)
    msm.set(
        other,
        element="chain",
        selection="all",
        chain_id=[{"A": "B", "B": "A"}[c] for c in labels],
    )
    swapped, heavy, numbers = selections(other)
    for ch, opposite in (("A", "B"), ("B", "A")):
        np.testing.assert_array_equal(swapped[ch], nodes[opposite])
        np.testing.assert_array_equal(heavy[ch], atoms[opposite])
        np.testing.assert_array_equal(numbers[ch], ids[opposite])
    # With labels exchanged MolSysMT now lists physical B first.
    pairs, _ = neighbors(other, heavy["A"], heavy["B"], CONTACT)
    groups = np.asarray(msm.get(other, element="atom", group_index=True))
    index = {g: i for i, g in enumerate(groups[combined])}
    check = np.zeros(counts.T.shape)
    for a, b in groups[pairs]:
        check[index[a] - n, index[b]] += 1
    np.testing.assert_array_equal(check.T, counts)
    contact_map = [
        [ids["A"][i], ids["B"][j], int(counts[i, j])]
        for i, j in zip(*np.nonzero(counts), strict=True)
    ]
    mapping = dict(
        residues=ids,
        nodes={k: v.tolist() for k, v in nodes.items()},
        heavy_atoms={k: len(v) for k, v in atoms.items()},
        contacts=contact_map,
    )
    return mapping, counts, other


def rigid_basis(xyz, components):
    """Use the isolated receptor's rigid subspace for both covariance blocks."""
    if components == 1:
        return np.ones((len(xyz), 1)) / np.sqrt(len(xyz))
    centred = xyz - xyz.mean(axis=0)
    basis = np.column_stack(
        [
            v.ravel()
            for axis in np.eye(3)
            for v in (np.broadcast_to(axis, centred.shape), np.cross(axis, centred))
        ]
    )
    if np.linalg.matrix_rank(basis) != 6:
        raise ValueError("Undefined receptor rotation")
    return np.linalg.qr(basis)[0]


def project(block, rigid):
    left = block - rigid @ (rigid.T @ block)
    return left - (left @ rigid) @ rigid.T


def covariance(model, components):
    """Build the full covariance from ElastNetMT's validated positive modes."""
    if components == 1:
        values = model.get_eigenvalues()[1:]
        vectors = model.get_eigenvectors()[:, 1:]
    else:
        values = model.get_eigenvalues()
        vectors = model.get_modes().reshape(len(values), -1).T
    if values[0] <= ATOL:
        raise ValueError("Unresolved internal mode")
    return (vectors / values) @ vectors.T, float(values[0])


def relaxed(matrix, split, rigid):
    """Independent dense Schur solve on the receptor-first matrix."""
    cross = matrix[:split, split:]
    reduced = matrix[:split, :split] - cross @ np.linalg.solve(
        matrix[split:, split:], cross.T
    )
    np.testing.assert_allclose(reduced, reduced.T, atol=ATOL, rtol=0)
    np.testing.assert_allclose(reduced @ rigid, 0, atol=ATOL, rtol=0)
    eig, vec = np.linalg.eigh(reduced)
    k = rigid.shape[1]
    if max(abs(eig[:k])) > ATOL or eig[k] <= ATOL:
        raise ValueError("Unresolved relaxed spectrum")
    return reduced, (vec[:, k:] / eig[k:]) @ vec[:, k:].T


def distances(cov, xyz, pairs, components):
    """Mean-square scalar differences or linearized distance changes."""
    i, j = pairs.T
    if components == 1:
        return cov[i, i] + cov[j, j] - 2 * cov[i, j]
    blocks = cov.reshape(len(xyz), 3, len(xyz), 3)
    d = xyz[j] - xyz[i]
    d /= np.linalg.norm(d, axis=1)[:, None]
    delta = (
        blocks[i, :, i, :]
        + blocks[j, :, j, :]
        - blocks[i, :, j, :]
        - blocks[j, :, i, :]
    )
    return np.einsum("ni,nij,nj->n", d, delta, d)


def interface(mapping):
    a, b, _ = zip(*mapping["contacts"], strict=True)
    sites = {"A": set(a), "B": set(b)}
    return sites, sorted(sites["A"] & sites["B"])


def edge_sets(ids, weights, site, common):
    available = {
        (ids[i], ids[j]) for i, j in zip(*np.nonzero(np.triu(weights, 1)), strict=True)
    }
    return dict(
        footprint=available.intersection(combinations(sorted(site), 2)),
        common_site=available.intersection(combinations(common, 2)),
    )


def score(pairs, baseline, ref):
    """Keep sufficient statistics to recover both mean and pair discrepancy."""
    if pairs.min() <= 0 or np.max(pairs - baseline) > ATOL:
        raise ValueError("Invalid distance variances")
    return dict(
        mean=float(pairs.mean()),
        mean_square_error=float(np.mean((pairs - ref) ** 2)),
        largest_change=float(np.max(pairs - baseline)),
    )


def gnm_control(raw, projected, base):
    difference = projected - base
    diagonal = difference.diagonal()
    pairs = diagonal[:, None] + diagonal[None, :] - 2 * difference
    return dict(
        raw_increases=int(np.sum((raw - base).diagonal() > 1e-9)),
        centred_increases=int(np.sum(diagonal > 1e-9)),
        centred_to_isolated_trace=float(np.trace(projected) / np.trace(base)),
        largest_pair_variance_change=float(pairs[np.triu_indices(len(base), 1)].max()),
    )


def patch(source, law, nodes, support, ids, receptor, name, amount):
    """A frozen edge intersection can omit contacts between two site nodes."""
    idx = {r: i for i, r in enumerate(ids)}
    i, j = np.asarray([(idx[a], idx[b]) for a, b in sorted(support)]).T
    expected = receptor.copy()
    expected[i, j] += amount / len(i)
    expected[j, i] += amount / len(i)
    if name == "common_edges":
        return weighted(source, nodes, law, expected)
    spring = enm.FootprintSpring(
        atom_indices=nodes[np.union1d(i, j)], added_weight=amount
    )
    model = network(source, nodes, law, spring)
    np.testing.assert_allclose(model.contact_weights, expected, rtol=0, atol=ATOL)
    return model


def cross_weights(unit, cross, factor):
    result = unit.copy()
    n = len(cross)
    result[:n, n:] = cross * factor
    result[n:, :n] = result[:n, n:].T
    return result


def transfer(full, cov, permutation, split, xyz, pairs, dim, weight):
    """Evaluate the other side of this fitted dimer with the cross weight frozen."""
    opposite = np.r_[split : len(full), :split]
    block = cov[np.ix_(permutation[split:], permutation[split:])]
    rigid = rigid_basis(xyz, dim)
    matrix, reduced = relaxed(full[np.ix_(opposite, opposite)], len(block), rigid)
    error = float(np.max(np.abs(project(block, rigid) - reduced)))
    return dict(
        weight=weight,
        projection_error=error,
        half_trace=float(np.trace(matrix) / 2),
        trace=float(np.trace(reduced)),
        pairs=distances(reduced, xyz, pairs, dim),
    )


def panel(source, mapping, counts, swapped, law):
    dim = 3 if law.startswith("anm") else 1
    nodes = {k: np.asarray(v) for k, v in mapping["nodes"].items()}
    ids = mapping["residues"]
    combined = np.concatenate((nodes["A"], nodes["B"]))
    n = len(nodes["A"])
    sides = {"A": np.arange(n), "B": np.arange(n, len(combined))}
    sites, common = interface(mapping)
    unit = network(source, combined, law)
    weights = unit.contact_weights
    cross = dict(count=counts, binary=(counts > 0).astype(float), ca=weights[:n, n:])
    supports = {}
    for ch, axis in sides.items():
        supports[ch] = edge_sets(
            ids[ch], weights[np.ix_(axis, axis)], sites[ch], common
        )
    shared = supports["A"]["common_site"] & supports["B"]["common_site"]
    for spec in supports.values():
        spec["common_edges"] = shared

    # Relabel the source and solve the resulting Cα dimer again. The copy
    # called A now denotes the original B. Match by source atom index.
    swapped_model = network(
        swapped, np.asarray(msm.select(swapped, selection=_NODES)), law
    )
    swapped_cov, _ = covariance(swapped_model, dim)
    result = {}
    xyz_by_chain = {k: coordinates(source)[0, nodes[k]] for k in "AB"}
    reporters = {
        k: np.asarray(list(combinations([ids[k].index(i) for i in common], 2)))
        for k in "AB"
    }
    transfers = {ch: {} for ch in "AB"}
    variances = {ch: {} for ch in "AB"}
    for ch, axis in sides.items():
        opposite = "B" if ch == "A" else "A"
        order = np.concatenate((axis, sides[opposite]))
        xyz = xyz_by_chain[ch]
        rigid = rigid_basis(xyz, dim)
        permutation = (order[:, None] * dim + np.arange(dim)).ravel()
        split = len(axis) * dim
        pairs = reporters[ch]
        isolated = network(source, nodes[ch], law)
        receptor = isolated.contact_weights
        np.testing.assert_array_equal(receptor, weights[np.ix_(axis, axis)])
        base, gap = covariance(isolated, dim)
        h = isolated.get_force_constant_matrix()
        np.testing.assert_allclose(project(base, rigid), base, atol=ATOL, rtol=0)
        b = distances(base, xyz, pairs, dim)
        variances[ch]["B"] = b
        entry = dict(
            B=dict(mean=float(b.mean()), trace=float(np.trace(base)), gap=gap),
            receptor_edges=int(receptor.sum() // 2),
            supports={
                k: [list(pair) for pair in sorted(v)] for k, v in supports[ch].items()
            },
            rows={},
        )
        result[ch] = entry
        rows = entry["rows"]
        for name, links in cross.items():
            nominal = float(links.sum())
            initial = (
                unit
                if name == "ca"
                else weighted(source, combined, law, cross_weights(weights, links, 1.0))
            )
            factors = {"raw" if name == "count" else "unit": 1.0}
            if name != "count":
                target = rows["count.raw"]
                factors["nominal"] = target["nominal"] / nominal
                matrix = initial.get_force_constant_matrix()[
                    np.ix_(permutation, permutation)
                ]
                try:
                    factors["relaxed"] = interface_scale(
                        matrix, len(axis), target["relaxed"], components=dim
                    )
                except ValueError as exc:
                    if "outside the tested" not in str(exc):
                        raise
                    rows[name + ".relaxed"] = dict(unavailable=str(exc))
            for match, factor in factors.items():
                key = f"{name}.{match}"
                model = (
                    initial
                    if factor == 1
                    else weighted(
                        source, combined, law, cross_weights(weights, links, factor)
                    )
                )
                cov, gap = covariance(model, dim)
                full = model.get_force_constant_matrix()[
                    np.ix_(permutation, permutation)
                ]
                raw = cov[np.ix_(permutation[:split], permutation[:split])]
                projected = project(raw, rigid)
                matrix, reduced = relaxed(full, split, rigid)
                error = float(np.max(np.abs(projected - reduced)))
                effect = distances(reduced, xyz, pairs, dim)
                variances[ch][key] = effect
                if match == "relaxed":
                    transfers[opposite][name] = transfer(
                        full,
                        cov,
                        permutation,
                        split,
                        xyz_by_chain[opposite],
                        reporters[opposite],
                        dim,
                        factor,
                    )
                if dim == 3:
                    direct = model.get_distance_fluctuations(axis[pairs])
                    np.testing.assert_allclose(direct, effect, atol=ATOL, rtol=0)
                if name == "count":
                    ref = effect
                if key == "ca.unit":
                    atoms = msm.select(
                        swapped, selection=_NODES + f' and chain_id == "{opposite}"'
                    )
                    swapped_axis = np.flatnonzero(
                        np.isin(swapped_model.atom_indices, atoms)
                    )
                    np.testing.assert_array_equal(swapped_axis, axis)
                    indices = (swapped_axis[:, None] * dim + np.arange(dim)).ravel()
                    replay = swapped_cov[np.ix_(indices, indices)]
                    entry["swap_error"] = float(
                        np.max(np.abs(project(replay, rigid) - reduced))
                    )
                    if dim == 1:
                        entry["gnm_control"] = gnm_control(raw, projected, base)
                    if law == "gnm75":
                        check = model.reduce(axis, environment_motion="relaxed")
                        np.testing.assert_array_equal(check.atom_indices, nodes[ch])
                        np.testing.assert_allclose(
                            check.get_force_constant_matrix(), matrix, atol=ATOL, rtol=0
                        )
                rows[key] = dict(
                    score(effect, b, ref),
                    trace=float(np.trace(reduced)),
                    nominal=float(np.trace(full[:split, :split] - h)),
                    relaxed=float(np.trace(matrix - h) / 2),
                    edges=int(np.count_nonzero(links)),
                    weight=factor,
                    gap=gap,
                    projection_error=error,
                )
        target = rows["count.raw"]
        for name, support in supports[ch].items():
            matches = (
                ("unit", "nominal", "relaxed") if name == "footprint" else ("relaxed",)
            )
            for match in matches:
                amount = len(support) if match == "unit" else target[match]
                model = patch(
                    source, law, nodes[ch], support, ids[ch], receptor, name, amount
                )
                cov, gap = covariance(model, dim)
                effect = distances(cov, xyz, pairs, dim)
                variances[ch][f"{name}.{match}"] = effect
                rows[f"{name}.{match}"] = dict(
                    score(effect, b, ref),
                    trace=float(np.trace(cov)),
                    nominal=amount,
                    relaxed=float(np.trace(model.get_force_constant_matrix() - h) / 2),
                    edges=len(support),
                    weight=amount / len(support),
                    gap=gap,
                )
    for ch, entry in result.items():
        data = variances[ch]
        entry["transferred"] = {}
        for name, values in transfers[ch].items():
            # Each original intrachain edge contributes one to the half-trace.
            pairs = values.pop("pairs")
            values["relaxed"] = values.pop("half_trace") - entry["receptor_edges"]
            entry["transferred"][name] = dict(
                values, **score(pairs, data["B"], data["count.raw"])
            )
            data[name + ".transferred"] = pairs
        if law == "anm12":
            entry["pair_variances"] = {key: v.tolist() for key, v in data.items()}
    return result


def generate():
    import ackredit

    path = msm.systems["TcTIM"]["1tcd.pdb"]
    if digest(path) != json.loads(PRIOR.read_text())["sha256"]:
        raise ValueError("Unexpected 1TCD source")
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("1TCD-R1 interface comparison", context=versions) as capture,
        enm.attribution(),
    ):
        source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
        mapping, counts, swapped = inputs(source)
        results = {law: panel(source, mapping, counts, swapped, law) for law in RADII}
        credit_sources()
    return dict(
        baseline_sha256=digest(PRIOR),
        sha256=digest(path),
        selection=_NODES,
        atom_selection=HEAVY,
        structure_index=0,
        pbc=False,
        n_modes="all",
        radii={
            name: QuantityRecord.from_quantity(
                puw.quantity(value, "angstrom"),
                field="interface." + name,
                unit="angstrom",
            ).to_dict()
            for name, value in {**RADII, "contact": CONTACT}.items()
        },
        mapping=mapping,
        results=results,
        versions=versions,
        attribution=capture.attribution.to_dict(),
    )


def close(a, b, field, tol=ATOL):
    if not np.isfinite(a) or not np.isfinite(b) or abs(a - b) > tol:
        raise ValueError(f"Inconsistent {field}")


def verify_credits(data):
    credits = data["attribution"]
    uses = credits["uses"]
    items = {i["id"]: i for i in credits["items"]}
    if credits["context"] != data["versions"] or set(items) != {
        u["item_id"] for u in uses
    }:
        raise ValueError("Changed attribution context")
    for doi, title, authors, year, role, context in ARTICLES:
        key = "doi:" + doi
        item = items.get(key)
        if not item or (item["doi"], item["title"], item["authors"], item["year"]) != (
            doi,
            title,
            authors,
            year,
        ):
            raise ValueError("Missing article metadata")
        if not any(
            u["item_id"] == key and role in u["roles"] and u["context"] == context
            for u in uses
        ):
            raise ValueError("Changed study credit")
    for key, role in [
        ("doi:10.1016/S1359-0278(97)00024-2", "scientific_criterion"),
        ("doi:10.1016/S0006-3495(01)76033-X", "scientific_criterion"),
        ("doi:10.1063/1.3013558", "scientific_criterion"),
        ("doi:10.1088/1478-3975/ac50ba", "scientific_background"),
        ("ref:allomt:partner_mechanics:", "reference_implementation"),
        ("software:molsysmt:" + data["versions"]["molsysmt"], "executed_software"),
    ]:
        if not any(u["item_id"].startswith(key) and role in u["roles"] for u in uses):
            raise ValueError("Missing method attribution")


def verify_rows(cell, ca_edges):
    b, rows = cell["B"], cell["rows"]
    if not all(np.isfinite(b[k]) and b[k] > 0 for k in ("mean", "trace", "gap")):
        raise ValueError("Invalid isolated chain")
    expected = {"count.raw", "common_site.relaxed", "common_edges.relaxed"}
    expected.update(
        f"{name}.{match}"
        for name in ("ca", "binary", "footprint")
        for match in ("unit", "nominal", "relaxed")
    )
    if set(rows) != expected:
        raise ValueError("Incomplete comparison")
    ref = rows["count.raw"]
    close(ref["nominal"], 495, "reference sum")
    close(ref["mean_square_error"], 0, "reference discrepancy")
    for key, row in rows.items():
        name, match = key.split(".")
        if "unavailable" in row:
            if key not in ("binary.relaxed", "ca.relaxed") or row != {
                "unavailable": "Target outside the tested cross-weight range"
            }:
                raise ValueError("Unexpected unavailable measurement")
            continue
        if not all(
            np.isfinite(row[k]) and row[k] > 0
            for k in ("mean", "trace", "gap", "relaxed", "weight")
        ):
            raise ValueError("Invalid model response")
        if (
            row["mean"] > b["mean"] + ATOL
            or row["trace"] > b["trace"] + ATOL
            or not np.isfinite(row["largest_change"])
            or row["largest_change"] > ATOL
        ):
            raise ValueError("Increased internal fluctuations")
        if (
            not np.isfinite(row["mean_square_error"])
            or row["mean_square_error"] < 0
            or row["mean_square_error"] + 1e-14 < (row["mean"] - ref["mean"]) ** 2
        ):
            raise ValueError("Inconsistent pair discrepancy")
        if match in ("unit", "raw"):
            close(row["weight"], 1, "unscaled weight")
        else:
            close(row[match], ref[match], "matched stiffness")
        if name in MOBILE:
            close(row["projection_error"], 0, "relaxed projection")
            if row["relaxed"] > row["nominal"] / 2 + ATOL or row["weight"] > 64:
                raise ValueError("Invalid mobile coupling")
            edges = ca_edges if name == "ca" else 98
        else:
            edges = len(cell["supports"][name])
            close(row["nominal"], row["relaxed"], "added site weight")
        if row["edges"] != edges or edges <= 0:
            raise ValueError("Inconsistent edge count")
        if name != "count":
            close(row["weight"] * edges, row["nominal"], "spring sum")


def verify_transfer(cell, opposite, primary):
    """Match transferred weights to the source side, never to the destination."""
    expected = {
        name
        for name in ("binary", "ca")
        if "unavailable" not in opposite["rows"][name + ".relaxed"]
    }
    if set(cell["transferred"]) != expected:
        raise ValueError("Incomplete transfer")
    rows = {k: v for k, v in cell["rows"].items() if "unavailable" not in v}
    for name, row in cell["transferred"].items():
        fitted = opposite["rows"][name + ".relaxed"]
        close(row["weight"], fitted["weight"], "transferred weight")
        close(row["projection_error"], 0, "transferred projection")
        if not (
            0 < row["relaxed"] <= fitted["nominal"] / 2 + ATOL
            and 0 < row["mean"] <= cell["B"]["mean"] + ATOL
            and 0 < row["trace"] <= cell["B"]["trace"] + ATOL
            and np.isfinite(row["largest_change"])
            and row["largest_change"] <= ATOL
            and np.isfinite(row["mean_square_error"])
            and row["mean_square_error"] >= 0
        ):
            raise ValueError("Invalid transfer")
        rows[name + ".transferred"] = row
    if primary:
        pairs = {k: np.asarray(v) for k, v in cell["pair_variances"].items()}
        if set(pairs) != {"B", *rows} or any(
            p.shape != (595,) or not np.all(np.isfinite(p) & (p > 0))
            for p in pairs.values()
        ):
            raise ValueError("Invalid primary pair panel")
        close(pairs["B"].mean(), cell["B"]["mean"], "primary baseline")
        for key, row in rows.items():
            for field, value in score(
                pairs[key], pairs["B"], pairs["count.raw"]
            ).items():
                close(value, row[field], "primary pair statistics")


def verify(data):
    """Reopen all arms against the source record without loading coordinates."""
    prior = json.loads(PRIOR.read_text())
    if (
        data["baseline_sha256"] != digest(PRIOR)
        or data["sha256"] != prior["sha256"]
        or data["selection"] != prior["selection"]
        or data["atom_selection"] != HEAVY
        or data["structure_index"] != 0
        or data["pbc"] is not False
        or data["n_modes"] != "all"
        or set(data["results"]) != set(RADII)
    ):
        raise ValueError("Changed sources or comparison design")
    for name, radius in {**RADII, "contact": CONTACT}.items():
        quantity = QuantityRecord.from_dict(data["radii"][name]).to_quantity(
            field="interface." + name, unit="angstrom", dimensionality={"[L]": 1}
        )
        if puw.get_value(quantity, to_unit="angstrom") != radius:
            raise ValueError("Changed contact cutoff")
    verify_credits(data)
    mapping = data["mapping"]
    sites, common = interface(mapping)
    contacts = mapping["contacts"]
    nodes = mapping["nodes"]["A"] + mapping["nodes"]["B"]
    if (
        nodes != sorted(set(nodes))
        or len(nodes) != 497
        or len(mapping["nodes"]["A"]) != 248
        or mapping["heavy_atoms"] != {"A": 1906, "B": 1912}
        or mapping["residues"] != {"A": list(range(4, 252)), "B": list(range(3, 252))}
        or len(common) != 35
        or len(sites["A"]) != 36
        or len(sites["B"]) != 35
        or any(sites[k] - set(mapping["residues"][k]) for k in "AB")
        or len({(a, b) for a, b, _ in contacts}) != len(contacts)
        or len(contacts) != 98
        or sum(n for _, _, n in contacts) != 495
        or any(type(n) is not int or n <= 0 for _, _, n in contacts)
    ):
        raise ValueError("Unexpected node or contact mapping")
    for law, panel in data["results"].items():
        if set(panel) != {"A", "B"}:
            raise ValueError("Missing receptor copy")
        ca_edges = panel["A"]["rows"]["ca.unit"]["edges"]
        shared = set.intersection(
            *(
                {tuple(v) for v in cell["supports"]["common_site"]}
                for cell in panel.values()
            )
        )
        for ch, cell in panel.items():
            close(cell["swap_error"], 0, "exchanged chain labels")
            available = cell["supports"]["footprint"]
            if available != sorted(
                [list(e) for e in {tuple(x) for x in available}]
            ) or any(a >= b or {a, b} - sites[ch] for a, b in available):
                raise ValueError("Invalid footprint")
            if cell["supports"]["common_site"] != [
                e for e in available if set(e) <= set(common)
            ] or cell["supports"]["common_edges"] != [list(e) for e in sorted(shared)]:
                raise ValueError("Changed common support")
            verify_rows(cell, ca_edges)
            verify_transfer(cell, panel["B" if ch == "A" else "A"], law == "anm12")
            if law.startswith("gnm"):
                old = next(
                    r
                    for r in prior["results"]
                    if r["chain"] == ch and r["cutoff_angstrom"] == RADII[law]
                )
                for k in (
                    "raw_increases",
                    "centred_increases",
                    "centred_to_isolated_trace",
                    "largest_pair_variance_change",
                ):
                    close(
                        cell["gnm_control"][k],
                        old[k],
                        "historical GNM",
                        prior["absolute_tolerance"],
                    )
                close(
                    cell["rows"]["ca.unit"]["trace"] / cell["B"]["trace"],
                    old["centred_to_isolated_trace"],
                    "GNM trace",
                    prior["absolute_tolerance"],
                )


def omission_ranges(variances, common):
    """Drop each reporter from scoring only, retaining the original mechanics."""
    pairs = np.asarray(list(combinations(common, 2)))
    masks = np.array([(pairs != i).all(axis=1) for i in common])
    b = np.asarray(variances["B"])
    ref = np.asarray(variances["count.raw"])
    means = (masks @ b) / masks.sum(axis=1)
    ranges = {}
    for key in ("binary.relaxed", "ca.relaxed", "footprint.relaxed"):
        if key not in variances:
            continue
        errors = np.asarray(variances[key]) - ref
        gap = 100 * np.abs(masks @ errors / masks.sum(axis=1)) / means
        rms = 100 * np.sqrt(masks @ (errors**2) / masks.sum(axis=1)) / means
        ranges[key] = dict(
            gap_points=[float(gap.min()), float(gap.max())],
            pair_rms_percent=[float(rms.min()), float(rms.max())],
        )
    return ranges


def summarize(data, law="anm12"):
    result = {}
    for ch, cell in data["results"][law].items():
        b = cell["B"]
        ref = cell["rows"]["count.raw"]["mean"]
        summary = {}
        rows = cell["rows"] | {
            k + ".transferred": v for k, v in cell["transferred"].items()
        }
        for name, row in rows.items():
            if "unavailable" in row:
                summary[name] = row
                continue
            summary[name] = dict(
                C=row["mean"],
                change=row["mean"] - b["mean"],
                effect_percent=100 * (row["mean"] / b["mean"] - 1),
                gap_points=100 * abs(row["mean"] - ref) / b["mean"],
                pair_rms_percent=100 * np.sqrt(row["mean_square_error"]) / b["mean"],
                trace_percent=100 * (row["trace"] / b["trace"] - 1),
            )
        result[ch] = dict(
            B=b["mean"],
            deletion_gap_points=100 * abs(b["mean"] - ref) / b["mean"],
            models=summary,
        )
        if law == "anm12":
            result[ch]["omissions"] = omission_ranges(
                cell["pair_variances"], interface(data["mapping"])[1]
            )
    return result


def bibliography(data):
    import ackredit

    return ackredit.Attribution.from_dict(data["attribution"]).report(format="bibtex")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--measure", action="store_true")
    mode.add_argument("--check", type=Path)
    mode.add_argument("--bibliography", type=Path)
    parser.add_argument("--law", choices=RADII)
    args = parser.parse_args()
    if args.law and not args.check:
        parser.error("Use --law with --check")
    data = (
        generate()
        if args.measure
        else json.loads((args.check or args.bibliography).read_text())
    )
    verify(data)
    if args.bibliography:
        print(bibliography(data))
    else:
        if args.check:
            data = summarize(data, args.law or "anm12")
        print(json.dumps(data, indent=2, allow_nan=False))
