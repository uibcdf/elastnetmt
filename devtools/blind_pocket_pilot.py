"""Freeze apo-only localization predictions, then evaluate independent references."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from time import perf_counter

ARMS = ("static", "single", "mixed")
TOP = 3
DISTANCE = 5.0
JACCARD = 0.30
PROBE = 1.4
CUTOFF = 12
AMPLITUDE = 0.5
DEDUP_DISTANCE = 3.0
DEDUP_JACCARD = 0.50


def _digest(path):
    return sha256(path.read_bytes()).hexdigest()


def _key(value):
    return tuple(value)


def _residue_axis(system):
    import molsysmt as msm

    groups, ids, names = msm.get(
        system, element="atom", group_index=True, group_id=True, group_name=True
    )
    axis = list(zip(ids, names, strict=True))
    if len(set(groups)) != len(set(axis)):
        raise ValueError("Ambiguous author residue identities")
    return axis


def _read_apo(path, chain):
    import molsysmt as msm

    source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    selector = (
        f'chain_id=="{chain}" and group_type=="amino acid" '
        'and atom_type not in ["H", "D"]'
    )
    system = msm.extract(source, selection=selector, structure_indices=0)
    alternates = msm.get(system, element="atom", alternate_location=True)
    if alternates is not None and alternates[0]:
        indices = [i for i, row in alternates[0].items() if "A" in row["location_id"]]
        if len(indices) != len(alternates[0]):
            raise ValueError("A defined alternate-A preparation is unavailable")
        msm.build.solve_atoms_with_alternate_location(
            system, selection=indices, location_id="A"
        )
    return system


def _samples(system):
    import numpy as np

    import elastnetmt as enm
    from elastnetmt import pyunitwizard as puw

    model = enm.AnisotropicNetworkModel(
        system,
        selection='atom_name=="CA"',
        cutoff=f"{CUTOFF} angstrom",
        engine="vectorized",
        pbc=False,
    )
    spectrum = model.get_low_modes(2)
    single = np.asarray([[-1, 0], [1, 0], [0, -1], [0, 1]], dtype=float)
    mixed = np.asarray([[-1, -1], [-1, 1], [1, -1], [1, 1]], dtype=float) / np.sqrt(2)
    for key, rows in (("single", single), ("mixed", mixed)):
        sample = enm.sample_modes(
            model,
            [0, 1],
            coefficients=puw.quantity(rows * AMPLITUDE, "angstrom"),
            spectrum=spectrum,
            output_selection="all",
            reconstruction="residue",
        )
        np.testing.assert_array_equal(
            sample.atom_indices, np.arange(len(_residue_axis(system)))
        )
        np.testing.assert_allclose(
            sample.nodal_rms_nm, AMPLITUDE / 10, atol=1e-12, rtol=0
        )
        yield key, sample


def _candidates(system, radii, axis, structure):
    import molsysmt as msm
    from topomt.dfnd import DelaunayFlowNetwork

    from elastnetmt import pyunitwizard as puw

    positions = msm.get(system, coordinates=True, structure_indices=structure)[0]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(positions, radii)
    query = network.get_topography(
        probe_radius=puw.quantity(PROBE, "angstrom"),
        connectivity_policy="local_capacity",
        workers=1,
    )
    for row in query["raw"]["wet_components"]:
        lining = sorted({axis[i] for i in row["atom_indices"]})
        if row["has_residence"] and len(lining) >= 3 and "marginal" not in row["flags"]:
            yield dict(
                structure_index=structure,
                component_key=row["component_key"],
                centroid_angstrom=[float(v) * 10 for v in row["center"]],
                lining=[list(key) for key in lining],
                topological_resident_volume_nm3=row["volume_topological_resident"],
                openings_in_local_capacity=row["n_external_links"],
            )


def _overlap(first, second):
    a = {_key(v) for v in first["lining"]}
    b = {_key(v) for v in second["lining"]}
    return len(a & b) / len(a | b) if a or b else 0.0


def _distance(first, second):
    from math import dist

    return dist(first["centroid_angstrom"], second["centroid_angstrom"])


def _rank(candidates):
    # Keep the strongest component across repeat detections near the same site.
    ordered = sorted(
        candidates,
        key=lambda row: (
            -row["topological_resident_volume_nm3"],
            row["structure_index"],
            row["component_key"],
        ),
    )
    ranked = []
    for candidate in ordered:
        if all(
            _distance(candidate, site) > DEDUP_DISTANCE
            or _overlap(candidate, site) < DEDUP_JACCARD
            for site in ranked
        ):
            ranked.append(candidate)
    return ranked


def predict(apo, chain):
    import ackredit
    import molsysmt as msm

    import elastnetmt as enm

    with ackredit.capture("Apo-only pocket pilot") as cap, enm.attribution():
        system = _read_apo(apo, chain)
        axis = _residue_axis(system)
        radii = msm.physchem.get_atomic_radius(system, definition="vdw")
        started = perf_counter()
        static = list(_candidates(system, radii, axis, 0))
        arms = {
            "static": dict(
                candidates=_rank(static), frames=1, elapsed_s=perf_counter() - started
            )
        }
        for key, sample in _samples(system):
            started = perf_counter()
            hits = [
                c
                for structure in range(4)
                for c in _candidates(sample.molecular_system, radii, axis, structure)
            ]
            arms[key] = dict(
                candidates=_rank(hits),
                frames=4,
                elapsed_s=perf_counter() - started,
                coefficient_nm=sample.coefficients_nm.tolist(),
                nodal_rms_nm=sample.nodal_rms_nm.tolist(),
            )
    return dict(
        apo_sha256=_digest(apo),
        apo=apo.name,
        chain=chain,
        arms=arms,
        criteria=dict(
            top=TOP,
            centroid_angstrom=DISTANCE,
            min_lining_jaccard=JACCARD,
            probe_angstrom=PROBE,
            connectivity_policy="local_capacity",
            anm_cutoff_angstrom=CUTOFF,
            nodal_amplitude_angstrom=AMPLITUDE,
            dedup_angstrom=DEDUP_DISTANCE,
            dedup_lining_jaccard=DEDUP_JACCARD,
        ),
        attribution=cap.attribution.to_dict(),
    )


def score(prediction, truth):
    """Score each arm on an aligned ligand centroid and common residue keys."""
    if prediction["apo_sha256"] != truth["apo_sha256"]:
        raise ValueError("Reference has a different apo input identity")
    if list(prediction["arms"]) != list(ARMS):
        raise ValueError("An explicit result is required for every arm")
    criteria = prediction["criteria"]
    top = criteria["top"]
    distance_limit = criteria["centroid_angstrom"]
    lining_minimum = criteria["min_lining_jaccard"]
    if (
        type(top) is not int
        or top <= 0
        or not 0 < distance_limit < float("inf")
        or not 0 <= lining_minimum <= 1
    ):
        raise ValueError("Invalid frozen localization criteria")
    result = {}
    for arm in ARMS:
        candidates = prediction["arms"][arm]["candidates"]
        if truth.get("status") != "measured":
            result[arm] = dict(
                status="unavailable_reference",
                hits=[],
                available_candidates=len(candidates),
            )
            continue
        common = {_key(v) for v in truth["common_lining_axis"]}
        hits = []
        for rank, site in enumerate(candidates[:top], start=1):
            mapped = {
                **site,
                "lining": [v for v in site["lining"] if _key(v) in common],
            }
            distance, overlap = _distance(site, truth), _overlap(mapped, truth)
            hits.append(
                dict(rank=rank, distance_angstrom=distance, lining_jaccard=overlap)
            )
        result[arm] = dict(
            status="hit"
            if any(
                row["distance_angstrom"] <= distance_limit
                and row["lining_jaccard"] >= lining_minimum
                for row in hits
            )
            else "miss",
            hits=hits,
            available_candidates=len(candidates),
        )
    return result


def _sealed_score(prediction, expected, truth):
    if _digest(prediction) != expected:
        raise ValueError("The prediction bytes differ from the sealed receipt")
    return score(json.loads(prediction.read_text()), json.loads(truth.read_text()))


def _holo_diagnostic(fitted, selection, axis, truth):
    import ackredit
    import molsysmt as msm

    receptor = msm.extract(fitted, selection=selection, structure_indices=0)
    radii = msm.physchem.get_atomic_radius(receptor, definition="vdw")
    with ackredit.capture("Ligand-deleted holo geometry diagnostic") as capture:
        ranked = _rank(_candidates(receptor, radii, axis, 0))
    common = set(map(tuple, truth["common_lining_axis"]))
    rows = []
    for rank, site in enumerate(ranked, start=1):
        site = {**site, "lining": [v for v in site["lining"] if tuple(v) in common]}
        distance = _distance(site, truth)
        overlap = _overlap(site, truth)
        if rank <= TOP or (distance <= DISTANCE and overlap >= JACCARD):
            rows.append(
                dict(rank=rank, distance_angstrom=distance, lining_jaccard=overlap)
            )
    return dict(
        all_ranked_candidates=len(ranked),
        result_rows=rows,
        attribution=capture.attribution.to_dict(),
    )


def reference(
    apo_path,
    apo_chain,
    holo_path,
    holo_chain,
    ligand,
    ligand_copies,
    *,
    holo_diagnostic=False,
):
    """Map one indexed holo site onto the frozen apo Cartesian and residue axes."""
    import ackredit
    import molsysmt as msm
    import numpy as np

    from elastnetmt import pyunitwizard as puw

    apo = _read_apo(apo_path, apo_chain)
    holo = msm.convert(holo_path, to_form="molsysmt.MolSys", structure_indices=0)
    chain = f'chain_id=="{holo_chain}"'
    protein = f'{chain} and group_type=="amino acid"'
    ligand_atoms = msm.select(
        holo,
        selection=f'{chain} and group_name=="{ligand}" and atom_type not in ["H", "D"]',
    )
    groups = msm.get(holo, element="atom", selection=ligand_atoms, group_index=True)
    if len(set(groups)) != ligand_copies:
        raise ValueError("The declared ligand copies do not match the holo chain")
    with ackredit.capture("PocketMiner indexed holo site") as cap:
        fit = msm.structure.least_rmsd_align(
            holo,
            selection=f'{protein} and atom_name=="CA"',
            reference_molecular_system=apo,
            reference_selection='atom_name=="CA"',
            selection_move="all",
            return_report=True,
            use_gpu=False,
        )
        report = fit["report"]
        if fit["molecular_system"] is None:
            return dict(
                source_sha256=_digest(holo_path),
                apo_sha256=_digest(apo_path),
                status="unavailable",
                reason=report["reason"],
            )
        fitted = fit["molecular_system"]
        holo_to_apo = dict(report["group_correspondence"])
        (neighbors,) = msm.structure.get_contacts(
            fitted,
            selection=f'{protein} and atom_type not in ["H", "D"]',
            selection_2=ligand_atoms,
            structure_indices=0,
            threshold="4.5 angstrom",
            pbc=False,
            output_type="pairs",
            output_indices="atom",
        )
        nearby_groups = msm.get(
            fitted,
            element="atom",
            selection=np.unique(np.asarray(neighbors)[:, 0]),
            group_index=True,
        )
        ids, names = msm.get(apo, element="group", group_id=True, group_name=True)
        by_group = list(zip(ids, names, strict=True))
        lining = sorted(
            {by_group[holo_to_apo[g]] for g in nearby_groups if g in holo_to_apo}
        )
        if not lining:
            raise ValueError("The holo ligand has no lining on the apo residue map")
        positions = puw.get_value(
            msm.get(fitted, coordinates=True, selection=ligand_atoms)[0],
            to_unit="angstrom",
        )
        doi = "10.1038/s41467-023-36699-3"
        ackredit.register_item(
            id=f"doi:{doi}",
            type="article",
            doi=doi,
            year=2023,
            title="Predicting locations of cryptic pockets from single protein structures using the PocketMiner graph neural network",
        )
        ackredit.track_item(f"doi:{doi}", roles=["evaluation_dataset"])
    truth = dict(
        source_sha256=_digest(holo_path),
        apo_sha256=_digest(apo_path),
        status="measured",
        centroid_angstrom=positions.mean(axis=0).tolist(),
        ligand_groups=sorted(set(map(int, groups))),
        ligand_atoms=len(ligand_atoms),
        lining=lining,
        common_lining_axis=sorted({by_group[i] for i in holo_to_apo.values()}),
        unmatched_ligand_lining_groups=sorted(
            set(map(int, nearby_groups)) - holo_to_apo.keys()
        ),
        alignment=report,
        attribution=cap.attribution.to_dict(),
    )
    if holo_diagnostic:
        selection = msm.select(
            fitted, selection=f'{protein} and atom_type not in ["H", "D"]'
        )
        groups = msm.get(fitted, element="atom", selection=selection, group_index=True)
        axis = [
            by_group[holo_to_apo[g]] if g in holo_to_apo else (f"unmapped:{g}", "UNK")
            for g in groups
        ]
        truth["holo_geometry_only"] = _holo_diagnostic(fitted, selection, axis, truth)
    return truth


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("predict")
    run.add_argument("apo", type=Path)
    run.add_argument("chain")
    measure = sub.add_parser("score")
    measure.add_argument("prediction", type=Path)
    measure.add_argument("sha256")
    measure.add_argument("truth", type=Path)
    resolve = sub.add_parser("reference")
    resolve.add_argument("apo", type=Path)
    resolve.add_argument("apo_chain")
    resolve.add_argument("holo", type=Path)
    resolve.add_argument("holo_chain")
    resolve.add_argument("ligand")
    resolve.add_argument("ligand_copies", type=int)
    resolve.add_argument("--holo-diagnostic", action="store_true")
    args = parser.parse_args()
    if args.command == "predict":
        record = predict(args.apo, args.chain)
    elif args.command == "score":
        record = _sealed_score(args.prediction, args.sha256, args.truth)
    else:
        record = reference(
            args.apo,
            args.apo_chain,
            args.holo,
            args.holo_chain,
            args.ligand,
            args.ligand_copies,
            holo_diagnostic=args.holo_diagnostic,
        )
    print(json.dumps(record, allow_nan=False, indent=2))
