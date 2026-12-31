"""Compare ligand representations on the fixed MBP and AdK receptor axes."""

import argparse
import json
from collections import Counter
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm

from . import bridge_weight as bridge
from . import distant_springs as ds
from . import mbp_footprint as fp
from . import mbp_geometry as geometry
from . import mbp_laws as study
from . import mbp_partner as mb

LAWS = (*ds.KERNELS, "unit12")
MATCHES = ("unit", "nominal", "relaxed")
SITE_RADIUS = 4.5
AP5_CONTROLS = {
    "carbon_phosphorus": {f"P{x}" for x in "ABGDE"},
    "carbon_oxygen": {f"O2{x}" for x in "ABGDE"},
    "carbon_nitrogen_a": {f"N{x}A" for x in (1, 3, 6, 7, 9)},
    "carbon_nitrogen_b": {f"N{x}B" for x in (1, 3, 6, 7, 9)},
}


def interface_scale(matrix, n, target, *, components=3):
    """Match the relaxed half-trace by varying only the cross springs.

    The first n nodes are the receptor. Sum the cross blocks in each
    partner row to recover the interface contribution to its diagonal.
    Each block is scalar for GNM or 3 by 3 for ANM. During the search
    only the partner block needs a solve. Check the final value against
    the full reduction.
    """
    if components not in (1, 3):
        raise ValueError("Expected scalar GNM or Cartesian ANM blocks")
    split = components * n
    cross = matrix[split:, :split]
    ligand = matrix[split:, split:]
    m = len(ligand) // components
    diagonal = np.zeros_like(ligand)
    idx = np.arange(m)
    blocks = diagonal.reshape(m, components, m, components)
    blocks[idx, :, idx, :] = -cross.reshape(m, components, n, components).sum(axis=2)
    nominal = np.trace(diagonal)
    if not (np.isfinite(target) and target > 0 and nominal > 0):
        raise ValueError("Positive target and interface required")
    gram = cross @ cross.T

    def trace_at(scale):
        block = ligand + (scale - 1) * diagonal
        feedback = np.trace(np.linalg.solve(block, gram))
        return (scale * nominal - scale**2 * feedback) / 2

    # Relaxed stiffness is monotone in positive cross weight. Reject
    # unsupported targets instead of returning the closest search endpoint.
    low, high = 0.0, 1.0
    while high < 64 and trace_at(high) < target:
        high *= 2
    if trace_at(high) < target - mb.ATOL:
        raise ValueError("Target outside the tested cross-weight range")
    for _ in range(55):
        mid = (low + high) / 2
        value = trace_at(mid)
        if abs(value - target) < 1e-10:
            return mid
        if value < target:
            low = mid
        else:
            high = mid
    raise ValueError("Unresolved relaxed stiffness")


def receptor_models(rec, meta, budget):
    """Rebuild the two joint weight controls and the unit-spring ANM."""
    near, far, bins, raw = ds.partition(rec, meta["anchors"])
    matched = ds.match(raw, ds.group_ids(bins, "joint", 2), "mean")
    matrices = {}
    for key, distant in zip(ds.KERNELS, matched, strict=True):
        w = ds.make_matrix(near, far, distant, ds.PRIMARY, budget)
        model = geometry.weighted_graph(rec.source, rec.ca, "all", w)
        matrices[key] = model.get_force_constant_matrix()
        np.testing.assert_allclose(
            np.trace(matrices[key]) / 2, budget, atol=mb.ATOL, rtol=0
        )
    matrices["unit12"], _ = study.operator(rec, 12, 1.0)
    return matrices


def site(rec):
    """Use the full ligand and the receptor heavy atoms for every footprint."""
    entry = rec.source
    atoms = np.asarray(sorted(rec.atoms.values()))
    pairs, _ = geometry.obs.neighbors(
        entry.system, atoms, entry.nodes["S"], SITE_RADIUS
    )
    ids = msm.get(
        entry.system, element="atom", selection=np.unique(pairs[:, 0]), group_id=True
    )
    return sorted(set(map(int, ids)))


def projections(rec, matrices, change, model=None):
    """Compare each reduced ANM with an independent intact force balance."""
    states = {}
    if model is not None:
        xyz = mb.coordinates(rec.source.system)[0, model.atom_indices]
        full = model.get_force_constant_matrix().copy()
        base = matrices["unit12"]
        block = full[: len(base), : len(base)]
        original = block.copy()
    for law, h in matrices.items():
        state = study.project(h + change, rec.loads)
        if model is not None:
            block[:] = original + (h - base)
            state["intact"] = study.constrained(full, xyz, rec.loads)
        states[law] = state
    return states


def mobile(rec, matrices, atoms, reference):
    """Change the receptor–ligand weights while preserving internal unit springs."""
    n = len(rec.ca)
    nodes = dict(R=rec.ca, S=atoms)
    unit = fp.network(rec.source.system, nodes, "RS", 12)
    np.testing.assert_array_equal(unit.contacts[:n, :n], rec.baseline)
    edges = int(unit.contacts[:n, n:].sum())
    if not edges:
        raise ValueError("Uncoupled ligand")
    factors = {"unit": 1.0}
    if reference is not None:
        factors["nominal"] = reference["cross_edges"] / edges
        factors["relaxed"] = interface_scale(
            unit.get_force_constant_matrix(), n, reference["relaxed_half_trace"]
        )
    rows = {}
    for match, factor in factors.items():
        if match == "unit":
            model = unit
        else:
            weights = unit.contact_weights.copy()
            weights[:n, n:] *= factor
            weights[n:, :n] *= factor
            model = geometry.weighted_graph(rec.source, unit.atom_indices, 12, weights)
        # The original heavy-atom reduction was already computed by ds.prepare.
        delta = (
            rec.partners["S"]
            if reference is None
            else fp.relaxed(model, n) - matrices["unit12"]
        )
        rows[match] = dict(
            weight=factor,
            nominal=float(model.contact_weights[:n, n:].sum()),
            relaxed=float(np.trace(delta) / 2),
            states=projections(rec, matrices, delta, model),
        )
    return dict(
        atoms=atoms.tolist(),
        cross_edges=edges,
        internal_edges=int(unit.contacts[n:, n:].sum() // 2),
        rows=rows,
    )


def footprint(rec, matrices, reference):
    residues = site(rec)
    positions = geometry.mapped_indices(rec.positions, residues)
    count = int(rec.baseline[np.ix_(positions, positions)].sum() // 2)
    if not count:
        raise ValueError("No internal footprint edges")
    rows = {}
    for key, amount in zip(
        MATCHES,
        (count, reference["cross_edges"], reference["relaxed_half_trace"]),
        strict=True,
    ):
        spring = enm.FootprintSpring(
            atom_indices=rec.ca[positions], added_weight=amount
        )
        h, w = study.operator(rec, 12, spring)
        np.testing.assert_array_equal(w > 0, rec.baseline)
        delta = h - matrices["unit12"]
        rows[key] = dict(
            weight=amount / count,
            nominal=float((w - rec.baseline).sum() / 2),
            relaxed=float(np.trace(delta) / 2),
            states=projections(rec, matrices, delta),
        )
    return dict(residues=residues, reinforced_edges=count, rows=rows)


def selections(ligand, names, elements):
    """Keep source order and select the same atom identities on both AP5 positions."""
    ap5 = len(ligand) == 57
    composition = Counter(C=20, N=10, O=22, P=5) if ap5 else Counter(C=12, O=11)
    atoms = list(zip(ligand, names, elements, strict=True))
    if Counter(elements) != composition or any(
        not name.startswith(e) for _, name, e in atoms
    ):
        raise ValueError("Unexpected ligand composition")
    result = {"heavy": list(ligand), "carbon": [i for i, _, e in atoms if e == "C"]}
    if ap5:
        if len(set(names)) != 57:
            raise ValueError("Ambiguous AP5 atom names")
        for key, extra in AP5_CONTROLS.items():
            if not extra.issubset(names):
                raise ValueError("Incomplete AP5 control")
            result[key] = [i for i, name, e in atoms if e == "C" or name in extra]
    return result


def measure_pose(rec, matrices, reference):
    entry = rec.source
    ligand = entry.nodes["S"]
    fields = msm.get(
        entry.system,
        element="atom",
        selection=ligand,
        atom_name=True,
        atom_type=True,
        output_type="dictionary",
    )
    names, elements = list(fields["atom_name"]), list(fields["atom_type"])
    options = {
        key: mobile(
            rec, matrices, np.asarray(atoms), None if key == "heavy" else reference
        )
        for key, atoms in selections(ligand, names, elements).items()
    }
    options["footprint"] = footprint(rec, matrices, reference)
    return dict(names=names, elements=elements, options=options)


def generate(paths):
    import ackredit

    prior = bridge.read_prior()
    sources = dict(zip(ds.SOURCES, paths, strict=True))
    results = {}
    with (
        ackredit.capture("Ligand resolution at matched stiffness") as capture,
        enm.attribution(),
    ):
        for family, codes in ds.PAIRS.items():
            panel = prior["panels"][family]
            for code in codes:
                meta = panel["cases"][code]["input"]
                rec, poses, observed = ds.prepare(code, sources[code], meta["anchors"])
                for field in ("positions", "names", "nodes", "near_edges", "reporters"):
                    if observed[field] != meta[field]:
                        raise ValueError("Changed receptor or ligand mapping")
                matrices = receptor_models(rec, meta, panel["budget"])
                results[code] = dict(
                    receptor={
                        law: study.project(h, rec.loads) for law, h in matrices.items()
                    },
                    poses={
                        k: measure_pose(other, matrices, meta["coupling"][k])
                        for k, other in poses.items()
                    },
                )
        geometry.credit_sources(include_maltose_protocol=True)
        ds.ak.credit_sources()
    return dict(
        distant_sha256=mb.digest(bridge.PRIOR),
        site_radius=ds.length_record("ligand_site", SITE_RADIUS),
        results=results,
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )


def check_states(states, meta, joint, name=None, base=None, *, intact=False):
    if set(states) != set(LAWS):
        raise ValueError("Missing receptor law")
    reporters = set(meta["reporters"])
    for law, state in states.items():
        study.check_spectrum(state, reporters)
        values = state["variance"]
        gap = state["first_positive"]
        if values is None or gap is None or not np.isfinite(gap):
            raise ValueError("Extra free motion or missing spectral gap")
        if base and any(
            values[k] > base[law]["variance"][k] + mb.ATOL for k in reporters
        ):
            raise ValueError("Increased compliance from added springs")
        if name and law in joint:
            expected = joint[law]["states"][name]["variance"]
            if any(abs(values[k] - expected[k]) > mb.ATOL for k in reporters):
                raise ValueError("Changed reference projection")
        if intact:
            study.check_values(state["intact"], reporters)
            if any(abs(values[k] - state["intact"][k]) > mb.ATOL for k in reporters):
                raise ValueError("Intact complex differs from reduction")


def check_pose(pose, key, meta, joint, base):
    target = meta["coupling"][key]
    ligand = meta["nodes"]["S"]
    selected = selections(ligand, pose["names"], pose["elements"])
    if set(pose["options"]) != {*selected, "footprint"}:
        raise ValueError("Incomplete representation panel")
    for option, spec in pose["options"].items():
        local = option == "footprint"
        heavy = option == "heavy"
        if local:
            residues = spec["residues"]
            if sorted(set(meta["positions"]).intersection(residues)) != residues:
                raise ValueError("Invalid footprint positions")
            edges = spec["reinforced_edges"]
            if edges > len(residues) * (len(residues) - 1) // 2:
                raise ValueError("Invalid footprint edge count")
        else:
            edges = spec["cross_edges"]
            size = len(selected[option])
            if (
                spec["atoms"] != selected[option]
                or edges > target["cross_edges"]
                or not 0
                < spec["internal_edges"]
                <= min(target["internal_edges"], size * (size - 1) // 2)
            ):
                raise ValueError("Invalid mobile ligand map")
            if heavy and (
                edges != target["cross_edges"]
                or spec["internal_edges"] != target["internal_edges"]
            ):
                raise ValueError("Changed reference contacts")
        if not edges > 0 or set(spec["rows"]) != ({"unit"} if heavy else set(MATCHES)):
            raise ValueError("Missing contacts or comparisons")
        for match, row in spec["rows"].items():
            k, nominal, relaxed = row["weight"], row["nominal"], row["relaxed"]
            if not (
                np.isfinite([k, nominal, relaxed]).all()
                and k > 0
                and abs(k * edges - nominal) <= mb.ATOL
                and relaxed > 0
                and (
                    abs(relaxed - nominal) <= mb.ATOL
                    if local
                    else relaxed <= nominal / 2 + mb.ATOL
                )
            ):
                raise ValueError("Inconsistent spring weights")
            if (
                (match == "unit" and k != 1)
                or (
                    (heavy or match == "nominal")
                    and abs(nominal - target["cross_edges"]) > mb.ATOL
                )
                or (
                    (heavy or match == "relaxed")
                    and abs(relaxed - target["relaxed_half_trace"]) > mb.ATOL
                )
            ):
                raise ValueError("Stiffness target missed")
            check_states(
                row["states"],
                meta,
                joint,
                key if heavy else None,
                base,
                intact=not local,
            )


def verify(data):
    """Check the archive against the two-protein control without reading structures."""
    prior = bridge.read_prior()
    results = data["results"]
    if (
        data["distant_sha256"] != mb.digest(bridge.PRIOR)
        or ds.read_lengths("ligand_site", data["site_radius"]) != SITE_RADIUS
        or set(results) != set(ds.SOURCES)
    ):
        raise ValueError("Changed inputs or footprint radius")
    for panel in prior["panels"].values():
        for code, case in panel["cases"].items():
            meta = case["input"]
            joint = next(
                row["responses"]
                for row in bridge.references(case)
                if bridge.primary(row)
            )
            base = results[code]["receptor"]
            check_states(base, meta, joint, "R")
            poses = results[code]["poses"]
            if set(poses) != set(meta["coupling"]):
                raise ValueError("Missing or unexpected ligand pose")
            for key, pose in poses.items():
                check_pose(pose, key, meta, joint, base)
    poses = results["1AKE"]["poses"]
    if poses["RS"]["names"] != poses["RB"]["names"]:
        raise ValueError("Different AP5 atom order")
    for key in ("carbon", "carbon_nitrogen_a", "carbon_nitrogen_b"):
        a, b = [poses[x]["options"][key]["rows"]["unit"] for x in ("RS", "RB")]
        for law in LAWS:
            first, second = [row["states"][law]["variance"] for row in (a, b)]
            if any(abs(first[k] - second[k]) > mb.ATOL for k in first):
                raise ValueError("Unchanged AP5 nodes gave different responses")


def summarize(data, law=LAWS[0], reporter="domains", matching=None):
    """Signed changes in percent and discrepancies from the heavy model in points."""
    result = {}
    for apo, bound in ds.PAIRS.values():
        a, b = [
            data["results"][code]["receptor"][law]["variance"] for code in (apo, bound)
        ]
        if reporter not in b:
            continue
        for key, pose in data["results"][bound]["poses"].items():
            effects = {}
            for name, option in pose["options"].items():
                for match, row in option["rows"].items():
                    if matching and match != matching and name != "heavy":
                        continue
                    value = row["states"][law]["variance"][reporter]
                    effects[f"{name}.{match}"] = study.percent(b[reporter], value)
            result[f"{bound}.{key}"] = dict(
                geometry_percent=study.percent(a[reporter], b[reporter]),
                coupling_percent=effects,
                gap_points={
                    k: abs(x - effects["heavy.unit"]) for k, x in effects.items()
                },
            )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--measure",
        type=Path,
        nargs=4,
        metavar=("1OMP.pdb", "1ANF.pdb", "4AKE.cif", "1AKE.cif"),
    )
    mode.add_argument("--check", type=Path)
    parser.add_argument(
        "--law",
        choices=LAWS,
        help="Receptor model for the checked summary",
    )
    parser.add_argument(
        "--reporter",
        choices=("domains", "wall", "common_domains", "nmp_core", "lid_core"),
        help="Load for the checked summary",
    )
    parser.add_argument(
        "--match",
        choices=MATCHES,
        help="Show one matching rule alongside the heavy-atom reference",
    )
    args = parser.parse_args()
    if args.measure and (args.law or args.reporter or args.match):
        parser.error(
            "--measure always runs the full panel. Select results with --check."
        )
    result = (
        generate(args.measure) if args.measure else json.loads(args.check.read_text())
    )
    verify(result)
    if args.check:
        result = summarize(
            result, args.law or LAWS[0], args.reporter or "domains", args.match
        )
    print(json.dumps(result, indent=2, allow_nan=False))
