"""Reopen signed 3PGF ensembles and compare geometry before and after relaxation."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import mbp_partner as mb

PROBES = (1.4, 1.0)
MIN_JACCARD = 0.4


def neighbors(system, first, second=None, cutoff=4.5):
    offsets, columns, distances = msm.structure.get_neighbors(
        system,
        selection=first,
        selection_2=second,
        structure_indices=0,
        threshold=puw.quantity(cutoff, "angstrom"),
        pbc=False,
        output_type="csr",
        num_threads=1,
    )
    distances = puw.get_value(distances, to_unit="nm")
    rows = np.repeat(first, np.diff(offsets))
    if second is None:
        mask = rows < first[columns]
        return np.column_stack((rows[mask], first[columns[mask]])), distances[mask]
    return np.column_stack((rows, second[columns])), distances


def relax(reference, proposal):
    """Restore short intrachain distances with weak tethers to the proposal."""
    import openmm

    system = openmm.System()
    springs = openmm.HarmonicBondForce()
    tether = openmm.CustomExternalForce("500*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for name in ("x0", "y0", "z0"):
        tether.addPerParticleParameter(name)
    xyz = msm.get(proposal, coordinates=True)
    for i, point in enumerate(puw.get_value(xyz[0], to_unit="nm")):
        system.addParticle(1)
        tether.addParticle(i, point)
    chains = np.asarray(msm.get(reference, element="atom", chain_index=True))
    pairs, distances = neighbors(reference, np.arange(len(chains)), cutoff=4)
    for (i, j), length in zip(pairs, distances, strict=True):
        if chains[i] == chains[j]:
            springs.addBond(int(i), int(j), length, 10000)
    system.addForce(tether)
    system.addForce(springs)
    context = msm.convert(
        system, to_form="openmm.Context", coordinates=xyz, platform="Reference"
    )
    report = msm.molecular_mechanics.potential_energy_minimization(
        context,
        in_place=True,
        return_report=True,
        max_iterations=200,
        force_tolerance=puw.quantity(0.1, "kJ/mol/nm"),
    )["report"]
    refined = msm.copy(proposal)
    msm.set(refined, coordinates=msm.get(context, coordinates=True))
    rms = report["force_rms"]
    return refined, dict(
        converged=report["converged"],
        iterations=report["iterations"],
        stop_reason=report["stop_reason"],
        springs=springs.getNumBonds(),
        force_rms_kj_mol_nm=None
        if rms is None
        else float(puw.get_value(rms, to_unit="kJ/mol/nm")),
    )


def contacts(system, local, keep, partner):
    pairs, _ = neighbors(system, local["R"], local[partner])
    return {tuple(map(int, pair)) for pair in keep[pairs]}


def contact_changes(original, observed):
    return dict(
        retained=len(original & observed),
        lost=sorted(original - observed),
        gained=sorted(observed - original),
    )


def areas(system, local, walls, binder_patch):
    """Extract each group of occluders before querying receptor atom areas."""
    views = ["R"]
    if "F" in local:
        views.append("RF")
    if "S" in local:
        views.append("RSF" if "F" in local else "RS")
    result = {}
    for view in views:
        subset = msm.extract(system, selection=mb.axis(local, view))
        area = msm.physchem.get_sasa(
            subset,
            selection=local["R"],
            probe_radius="1.4 angstrom",
            pbc=False,
            n_sphere_points=240,
            num_threads=1,
        )
        values = puw.get_value(area[0], to_unit="angstrom**2")
        result[view] = dict(
            receptor=float(values.sum()),
            sugar_wall=float(values[walls].sum()),
            binder_patch=float(values[binder_patch].sum()),
        )
    return result


def geometry(system, keep, local, receptor_nodes, domains, baseline, walls, patch):
    xyz = mb.coordinates(system)[0]
    distance = np.linalg.norm(mb.centre_vector(xyz[receptor_nodes], domains))
    screen = msm.structure.get_steric_overlaps(
        system,
        exclude_bonded_within=3,
        overlap_threshold="0.04 nm",
        pbc=False,
        max_witnesses=0,
    )
    return dict(
        centre_distance_angstrom=float(distance),
        overlaps=screen["n_overlaps"],
        unassessed_pairs=screen["n_pairs_unassessed"],
        contacts={
            k: contact_changes(baseline[k], contacts(system, local, keep, k))
            for k in ("S", "F")
            if k in local
        },
        sasa_angstrom2=areas(system, local, walls, patch),
    )


def detect(system, region, radii):
    """One fixed receptor cutout and two independent DFND queries."""
    from topomt.dfnd import DelaunayFlowNetwork

    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        msm.get(system, selection=region, element="atom", coordinates=True)[0],
        radii,
        atom_indices=region,
    )
    results = {}
    for probe in PROBES:
        raw = network.get_topography(
            probe_radius=puw.quantity(probe, "angstrom"),
            connectivity_policy="local_capacity",
            workers=1,
        )["raw"]
        results[str(probe)] = [
            row for row in raw["wet_components"] if row["has_residence"]
        ]
    return results


def observation(components, wall):
    wall = set(wall)
    candidates = [
        c
        for c in components
        if len(wall.intersection(c["atom_indices"])) >= 0.5 * len(wall)
    ]
    if len(candidates) != 1:
        return dict(
            state="unknown",
            reason="ambiguous" if candidates else "unmapped",
            alternatives=[c["component_key"] for c in candidates],
        )
    hit = candidates[0]
    if "marginal" in hit["flags"]:
        return dict(state="unknown", reason="marginal")
    return dict(
        state="open" if hit["n_external_links"] else "closed",
        **{
            k: hit[k]
            for k in (
                "component_key",
                "support_key",
                "atom_indices",
                "external_link_keys",
                "flags",
                "n_resident_nodes",
            )
        },
    )


def compare_site(reference, detected, wall):
    from topomt.dfnd.lineage import match_results

    observations = {}
    for key, rows in detected.items():
        current = observation(rows, wall)
        if reference is not None:
            root = observation(reference[key], wall)
            matches = match_results(reference[key], rows, min_jaccard=MIN_JACCARD)
            current["matches"] = [
                m
                for m in matches
                if m["a"] == root.get("component_key")
                or m["b"] == current.get("component_key")
            ]
        observations[key] = current
    return observations


def summaries(rows, stage, parents):
    result = {}
    for key, root in rows[0]["local_dfnd"].items():
        states = {0: root["state"]}
        unresolved = []
        for row in rows[1:]:
            i = row["structure_index"]
            if stage == "relaxed" and row["minimization"]["converged"] is not True:
                continue
            current = row[stage]["local_dfnd"][key]
            states[i] = current["state"]
            matches = current["matches"]
            if (
                len(matches) != 1
                or matches[0]["a"] != root.get("component_key")
                or matches[0]["b"] != current.get("component_key")
                or matches[0]["jaccard"] < MIN_JACCARD
            ):
                unresolved.append((0, i))
        result[key] = enm.summarize_sampled_access(
            parents, states, unresolved_edges=unresolved
        )
    return result


def full_reference(source, atoms, walls):
    """Inspect possible mergers with the exterior in the two uncut reference views."""
    views = {}
    for view in ("R", "RF"):
        indices = mb.axis(atoms, view)
        radii = msm.physchem.get_atomic_radius(
            source, selection=indices, definition="vdw"
        )
        views[view] = {}
        for key, components in detect(source, indices, radii).items():
            # Keep every component touching the declared wall, including minor ones.
            hits = []
            for comp in components:
                support = set(comp["atom_indices"])
                shared = sorted(support.intersection(walls.tolist()))
                if shared:
                    hits.append(
                        dict(
                            component_key=comp["component_key"],
                            lining_atoms=len(support),
                            wall_atoms=shared,
                            external_links=comp["n_external_links"],
                            flags=comp["flags"],
                        )
                    )
            views[view][key] = hits
    return views


def measure(directory, manifest, source, atoms, nodes, domains, *, save_relaxed=None):
    # The pinned receptor occupies the first atom block of every extraction.
    np.testing.assert_array_equal(atoms["R"], np.arange(len(atoms["R"])))
    full = mb.axis(atoms, "RSF")
    np.testing.assert_array_equal(full, np.arange(len(full)))
    baseline = {k: contacts(source, atoms, full, k) for k in "SF"}
    walls, patch = [np.asarray(sorted({i for i, _ in baseline[k]})) for k in "SF"]
    pairs, _ = neighbors(source, atoms["R"], atoms["S"], cutoff=6)
    region = np.unique(pairs[:, 0])
    radii = msm.physchem.get_atomic_radius(source, selection=region, definition="vdw")
    root = detect(source, region, radii)
    uncut = full_reference(source, atoms, walls)
    systems = {}
    for condition in mb.CONDITIONS:
        path = directory / f"{condition}.npz"
        if mb.digest(path) != manifest["files"][condition]:
            raise ValueError("The saved ensemble does not match the manifest")
        sample = enm.load_result(path)
        keep = mb.axis(atoms, condition)
        local = {k: np.searchsorted(keep, atoms[k]) for k in condition}
        np.testing.assert_array_equal(sample.atom_indices, np.arange(len(keep)))
        np.testing.assert_array_equal(keep[sample.node_atom_indices], nodes["R"])
        np.testing.assert_array_equal(sample.parents, [-1, 0, 0])
        np.testing.assert_array_equal(sample.generations, [0, 1, 1])
        reference = msm.extract(sample.molecular_system, structure_indices=0)
        np.testing.assert_array_equal(
            mb.coordinates(reference)[0], mb.coordinates(source)[0, keep]
        )

        def inspect(system):
            result = geometry(
                system, keep, local, nodes["R"], domains, baseline, walls, patch
            )
            displacement = (
                mb.coordinates(system)[0, nodes["R"]]
                - mb.coordinates(reference)[0, nodes["R"]]
            )
            result["receptor_rms_angstrom"] = float(
                np.linalg.norm(displacement) / np.sqrt(len(displacement))
            )
            return result

        rows = [
            dict(
                structure_index=0,
                **inspect(reference),
                local_dfnd=compare_site(None, root, walls),
            )
        ]
        for i in (1, 2):
            proposal = msm.extract(sample.molecular_system, structure_indices=i)
            refined, report = relax(reference, proposal)
            if save_relaxed is not None:
                out = save_relaxed / f"{condition}-{i}.h5msm"
                msm.h5msm.write(refined, str(out), format_version="1.0")
                np.testing.assert_array_equal(
                    mb.coordinates(msm.h5msm.read(str(out))), mb.coordinates(refined)
                )
            row = dict(structure_index=i, minimization=report)
            for stage, system in (("proposal", proposal), ("relaxed", refined)):
                row[stage] = inspect(system)
                row[stage]["local_dfnd"] = compare_site(
                    root, detect(system, region, radii), walls
                )
            rows.append(row)
        systems[condition] = dict(
            seed=sample.seed,
            parents=sample.parents.tolist(),
            generations=sample.generations.tolist(),
            proposals=sample.proposal_history,
            structures=rows,
            local_access={
                stage: summaries(rows, stage, sample.parents)
                for stage in ("proposal", "relaxed")
            },
        )
    return dict(
        contact_cutoff_angstrom=4.5,
        contacts={k: sorted(v) for k, v in baseline.items()},
        receptor_region=region.tolist(),
        dfnd_method="local_capacity",
        region_cutoff_angstrom=6,
        probe_radii_angstrom=list(PROBES),
        minimum_jaccard=MIN_JACCARD,
        whole_protein_connectivity="unknown",
        uncut_reference=uncut,
        conditions=systems,
    )


def credit_sasa():
    import ackredit

    doi = "10.1016/0022-2836(73)90011-9"
    ackredit.register_item(
        id=f"doi:{doi}",
        type="article",
        doi=doi,
        year=1973,
        title="Environment and exposure to solvent of protein atoms. Lysozyme and insulin",
        authors=["Shrake, A.", "Rupley, J. A."],
    )
    ackredit.track_item(
        f"doi:{doi}",
        roles=["scientific_criterion"],
        context={"method": "Shrake-Rupley"},
    )


def analyze(path, directory, *, save_relaxed=None):
    import ackredit
    import openmm
    import topomt

    manifest = json.loads((directory / "manifest.json").read_text())
    data = manifest["record"]
    check_mechanics(data)
    if save_relaxed is not None:
        save_relaxed.mkdir(exist_ok=False)
    with ackredit.capture("3PGF geometry") as capture, enm.attribution():
        data["geometry"] = measure(
            directory, manifest, *mb.prepare(path), save_relaxed=save_relaxed
        )
        methods = [
            "lbfgs",
            f"molsysmt:{msm.__version__}",
            f"openmm:{openmm.__version__}",
        ]
        if openmm.__version__.split(".")[0] == "8":
            methods.append("openmm8")
        record("3PGF intrachain elastic relaxation", methods)
        credit_sasa()
    data["geometry"]["attribution"] = capture.attribution.to_dict()
    data["versions"].update(openmm=openmm.__version__, topomt=topomt.__version__)
    return data


def check_mechanics(data):
    if (
        data["sha256"] != mb.SOURCE
        or data["sampling"] != mb.SAMPLING
        or data["sampling_cutoff_angstrom"] != mb.CUTOFFS[0]
        or data["structure_index"] != 0
        or data["source_atom_intervals"]
        != {"R": [0, 2777], "F": [2777, 6075], "S": [6075, 6098]}
        or data["anchor_counts"] != [155, 188]
    ):
        raise ValueError("Inconsistent source or signed sampling settings")
    for cutoff, run in zip(mb.CUTOFFS, data["mechanics"], strict=True):
        if (
            run["cutoff_angstrom"] != cutoff
            or run["direct_sugar_binder_springs"] != 0
            or not 0 <= run["max_stiffness_error"] <= mb.ATOL
        ):
            raise ValueError("Invalid stiffness control")
        values = {}
        for key, size in zip(mb.CONDITIONS, (358, 381, 794, 817), strict=True):
            row = run["conditions"][key]
            x = row["relaxed_variance"]
            if (
                row["nodes"] != size
                or row["full_nullity"] != 6
                or not x > 0
                or not np.isclose(row["full_variance"], x, atol=mb.ATOL, rtol=0)
            ):
                raise ValueError("Full and relaxed networks disagree")
            values[key] = x
        for single in ("RS", "RF"):
            if not values["RSF"] - mb.ATOL <= values[single] <= values["R"] + mb.ATOL:
                raise ValueError("Positive springs increased the variance")
        expected = mb.contrast(values, run["additive_variance"])
        if not abs(expected["residual"]) <= mb.ATOL or any(
            not np.isclose(run[k], v, rtol=0, atol=1e-14) for k, v in expected.items()
        ):
            raise ValueError("Inconsistent variance cycle")


def check_geometry(row, condition, baseline):
    if (
        row["unassessed_pairs"]
        or row["overlaps"] < 0
        or not np.isfinite(row["centre_distance_angstrom"])
        or not np.isfinite(row["receptor_rms_angstrom"])
    ):
        raise ValueError("Incomplete molecular measurements")
    if set(row["contacts"]) != set(condition[1:]):
        raise ValueError("Incorrect partner set")
    for partner, change in row["contacts"].items():
        lost, gained = (set(map(tuple, change[k])) for k in ("lost", "gained"))
        original = baseline[partner]
        if (
            not lost <= original
            or gained & original
            or change["retained"] + len(lost) != len(original)
            or len(lost) != len(change["lost"])
            or len(gained) != len(change["gained"])
        ):
            raise ValueError("Inconsistent contact changes")
    views = row["sasa_angstrom2"]
    order = (
        ["R"]
        + (["RF"] if "F" in condition else [])
        + ([condition] if "S" in condition else [])
    )
    if set(views) != set(order):
        raise ValueError("Missing occupation control")
    for region in ("receptor", "sugar_wall", "binder_patch"):
        areas = [views[v][region] for v in order]
        if not (
            0 <= areas[0] < np.inf
            and all(0 <= b <= a + mb.ATOL for a, b in zip(areas, areas[1:]))
        ):
            raise ValueError("Removing occluders decreased exposed area")
    if set(row["local_dfnd"]) != set(map(str, PROBES)):
        raise ValueError("Unexpected DFND probes")
    wall = {i for i, _ in baseline["S"]}
    for hit in row["local_dfnd"].values():
        if hit["state"] == "unknown":
            if hit["reason"] not in ("ambiguous", "unmapped", "marginal"):
                raise ValueError("Unexplained missing observation")
        elif (
            hit["state"] != ("open" if hit["external_link_keys"] else "closed")
            or len(wall.intersection(hit["atom_indices"])) < 0.5 * len(wall)
            or "marginal" in hit["flags"]
        ):
            raise ValueError("Inconsistent local DFND observation")


def verify(data):
    """Replay the contrasts, contact counts and site summaries without new solves."""
    check_mechanics(data)
    geo = data["geometry"]
    if (
        geo["probe_radii_angstrom"] != list(PROBES)
        or geo["minimum_jaccard"] != MIN_JACCARD
        or geo["whole_protein_connectivity"] != "unknown"
        or geo["contact_cutoff_angstrom"] != 4.5
        or geo["region_cutoff_angstrom"] != 6
        or geo["dfnd_method"] != "local_capacity"
    ):
        raise ValueError("Unexpected measurement settings")
    baseline = {k: set(map(tuple, v)) for k, v in geo["contacts"].items()}
    if (len(baseline["S"]), len(baseline["F"])) != (177, 412):
        raise ValueError("Incorrect reference contacts")
    wall = {i for i, _ in baseline["S"]}
    if (
        not wall <= set(geo["receptor_region"])
        or len(set(geo["receptor_region"])) != 114
    ):
        raise ValueError("Incomplete receptor region")
    for view in ("R", "RF"):
        for probe in PROBES:
            hits = geo["uncut_reference"][view][str(probe)]
            if not hits or any(
                not set(hit["wall_atoms"]) <= wall
                or not 0 < len(hit["wall_atoms"]) <= hit["lining_atoms"]
                for hit in hits
            ):
                raise ValueError("Unexpected wall support in the uncut reference")
    results = {}
    for condition in mb.CONDITIONS:
        run = geo["conditions"][condition]
        rows = run["structures"]
        if (
            run["parents"] != [-1, 0, 0]
            or run["generations"] != [0, 1, 1]
            or run["seed"] != 0
            or [r["structure_index"] for r in rows] != [0, 1, 2]
        ):
            raise ValueError("Unexpected sampling tree")
        check_geometry(rows[0], condition, baseline)
        if rows[0]["receptor_rms_angstrom"] != 0 or any(
            pairs["lost"] or pairs["gained"] for pairs in rows[0]["contacts"].values()
        ):
            raise ValueError("Reference geometry changed during extraction")
        for index, (draw, row) in enumerate(
            zip(run["proposals"], rows[1:], strict=True)
        ):
            if (
                draw["status"] != "retained"
                or draw["parent_structure_index"] != 0
                or draw["cluster_index"] != index
                or draw["draw_index"] != index
                or draw["structure_index"] != index + 1
                or not np.isclose(draw["node_rms_nm"], 0.03)
                or not np.isclose(row["proposal"]["receptor_rms_angstrom"], 0.3)
                or np.sign(draw["scaled_modal_coefficients"][0]) != 2 * index - 1
            ):
                raise ValueError("Invalid signed proposal map")
            report = row["minimization"]
            rms = report["force_rms_kj_mol_nm"]
            if (
                report["converged"] is True
                and (rms is None or not 0 <= rms <= 0.1)
                or not 0 <= report["iterations"] <= 200
            ):
                raise ValueError("Unconfirmed geometric relaxation")
            for stage in ("proposal", "relaxed"):
                check_geometry(row[stage], condition, baseline)
        for stage in ("proposal", "relaxed"):
            if summaries(rows, stage, run["parents"]) != run["local_access"][stage]:
                raise ValueError("Inconsistent local site summary")
        results[condition] = dict(
            converged=sum(r["minimization"]["converged"] is True for r in rows[1:]),
            local_counts={
                k: r["counts"] for k, r in run["local_access"]["relaxed"].items()
            },
        )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--save-relaxed",
        type=Path,
        help="New directory for the relaxed H5MSM structures",
    )
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--check", type=Path, help="Replay a saved JSON record offline")
    inputs.add_argument(
        "--measure",
        nargs=2,
        type=Path,
        metavar=("CIF", "DIRECTORY"),
        help="Measure the ensembles produced by devtools.mbp_partner",
    )
    args = parser.parse_args()
    if args.check:
        if args.save_relaxed:
            parser.error("--save-relaxed requires --measure")
        output = verify(json.loads(args.check.read_text()))
    else:
        output = analyze(*args.measure, save_relaxed=args.save_relaxed)
        verify(output)
    print(json.dumps(output, indent=2, allow_nan=False))
