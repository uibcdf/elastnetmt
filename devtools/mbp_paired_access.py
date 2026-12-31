"""Measure mapped maltose centers on uncut 3PGF occupancy views."""

import argparse
import json
import sys
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
import topomt as tpm

import elastnetmt as enm
from devtools import mbp_observations as observations
from devtools import mbp_partner as mb
from elastnetmt import pyunitwizard as puw

RING_NAMES = ("C1", "C2", "C3", "C4", "C5", "O5")
PROBES = (1.0, 1.4)
# Straight solvent directions selected on the deposited R+Fab geometry.
REFERENCE_RAYS = {
    "1": (-0.5719913334756822, -0.6218480117140353, 0.534912109375),
    "2": (-0.9930471278907603, -0.027325894650904216, 0.114501953125),
}
# Each contrast adds exactly one component.
PAIRS = (("R", "RS"), ("R", "RF"), ("RF", "RSF"), ("RS", "RSF"))


def _anchors(system, sugar):
    groups, names = msm.get(
        system, element="atom", selection=sugar, group_id=True, atom_name=True
    )
    lookup = dict(zip(zip(groups, names, strict=True), sugar.tolist(), strict=True))
    return {group: [lookup[group, name] for name in RING_NAMES] for group in ("1", "2")}


def _atom_keys(system, selection):
    fields = msm.get(
        system,
        element="atom",
        selection=selection,
        chain_id=True,
        group_id=True,
        group_name=True,
        atom_name=True,
    )
    keys = dict(zip(selection.tolist(), zip(*fields, strict=True), strict=True))
    if len(set(keys.values())) != len(keys):
        raise ValueError("Atom keys must distinguish assembly copies and atoms")
    return keys


def _transfer_centers(reference, system, atoms, anchors):
    pairs, _ = observations.neighbors(reference, atoms["R"], atoms["S"])
    wall = np.unique(pairs[:, 0]).tolist()
    if len(wall) != 63:
        raise ValueError("Unexpected 3PGF reference wall axis")
    if system is reference:
        transferred, report = reference, None
    else:
        fit = msm.structure.least_rmsd_fit(
            reference,
            selection=atoms["S"].tolist(),
            selection_fit=wall,
            reference_molecular_system=system,
            reference_selection_fit=wall,
            structure_indices=0,
            return_report=True,
            use_gpu=False,
        )
        transferred, report = fit["molecular_system"], fit["report"]
        if transferred is None:
            raise ValueError(f"Unresolved center transfer: {report['reason']}")
    xyz = puw.get_value(msm.get(transferred, coordinates=True)[0], to_unit="nm")
    current = puw.get_value(msm.get(system, coordinates=True)[0], to_unit="nm")
    centers = {key: xyz[ids].mean(axis=0) for key, ids in anchors.items()}
    physical = {key: current[ids].mean(axis=0) for key, ids in anchors.items()}
    return centers, dict(
        source_wall_atom_indices=wall,
        rigid_fit=report,
        distance_from_current_ring_center_nm={
            key: float(np.linalg.norm(centers[key] - physical[key])) for key in centers
        },
    )


def _point(topo, xyz, keys, backend):
    try:
        data = topo.get_probe_access_profile(puw.quantity(xyz, "nm"), backend=backend)
    except (RuntimeError, ValueError) as exc:
        return dict(status="unavailable_query", reason=f"{type(exc).__name__}: {exc}")
    (s,) = data["samples"]
    openings = s["openings"]
    wall = None
    if s["feature_id"] is not None:
        support = topo.get_feature_atom_contacts(s["feature_id"])
        if support["component_key"] != s["component_key"]:
            raise ValueError("Probe and wall have different owners")
        wall = [keys[int(a)] for a in support["wall_atom_indices"]]
    return dict(
        status="measured",
        hull=data["hull"],
        mesh_key=data["mesh_key"],
        result_key=s["result_key"],
        center_nm=data["position_nm"],
        fit_limit_nm=[
            float(puw.get_value(bound, to_unit="nm"))
            for bound in data["fit_limit_interval"]
        ],
        fit=s["fit"],
        access=s["access"],
        reason=s["reason"],
        component_key=s["component_key"],
        openings=None
        if openings is None
        else [
            [keys[int(a)] for a in opening["atom_indices"]]
            for opening in openings.values()
        ],
        wall=wall,
    )


def _view(system, selected, centers, probe, xyz, keys, backend, dry_adjacency):
    topo = tpm.get_topography(
        system,
        selection=selected.tolist(),
        structure_indices=0,
        method="dfnd",
        hydrogen_policy="include",
        probe_radius=puw.quantity(probe, "angstrom"),
        connectivity_policy="shared_faces",
        dry_adjacency=dry_adjacency,
        min_size=0,
        backend=backend,
        workers=1,
    )
    captured = topo.dfnd.mesh.atoms
    np.testing.assert_array_equal(captured.index_map, selected)
    np.testing.assert_allclose(captured.coords, xyz[selected], rtol=0, atol=1e-12)
    points = {
        name: _point(topo, center, keys, backend) for name, center in centers.items()
    }
    return points, {
        int(i): float(r) for i, r in zip(selected, captured.radii, strict=True)
    }


def _contrast(before, after):
    if before["status"] != "measured" or after["status"] != "measured":
        return "unavailable_query"
    if before["center_nm"] != after["center_nm"]:
        raise ValueError("The occupancy views received different probe centers")
    if before["hull"] != "interior" or after["hull"] != "interior":
        return "unresolved_hull"
    if before["fit"] == "free" and after["fit"] != "free":
        return "center_excluded"
    if before["fit"] != "free" or after["fit"] != "free":
        return "unresolved_fit"
    pair = before["access"], after["access"]
    if pair == ("enclosed", "open"):
        raise ValueError("Added excluded volume apparently restored access")
    return {
        ("open", "open"): "both_open",
        ("open", "enclosed"): "lost_access",
        ("enclosed", "enclosed"): "both_enclosed",
    }.get(pair, "unresolved_access")


def _measure(system, atoms, keys, centers, stages, backend, dry_adjacency, probes):
    xyz = puw.get_value(msm.get(system, coordinates=True)[0], to_unit="nm")
    rows = {}
    for probe in probes:
        by_view, radii = {}, {}
        for view in mb.CONDITIONS:
            print(f"{stages} {probe} angstrom {view}", file=sys.stderr, flush=True)
            selected = mb.axis(atoms, view)
            points, radii[view] = _view(
                system, selected, centers, probe, xyz, keys, backend, dry_adjacency
            )
            by_view[view] = dict(atoms=len(selected), points=points)
        for first, second in PAIRS:
            if any(radii[second][i] != radius for i, radius in radii[first].items()):
                raise ValueError("Atom radii changed between occupancy views")
        rows[str(probe)] = dict(
            views=by_view,
            contrasts={
                f"{first}_to_{second}": {
                    key: _contrast(
                        by_view[first]["points"][key], by_view[second]["points"][key]
                    )
                    for key in centers
                }
                for first, second in PAIRS
            },
        )
    return dict(
        stage=stages,
        centers_nm={k: v.tolist() for k, v in centers.items()},
        probes=rows,
    )


def _steric_fit(system, atoms, keys, centers, stage):
    xyz = puw.get_value(msm.get(system, coordinates=True)[0], to_unit="nm")
    views = {}
    for view in mb.CONDITIONS:
        selected = mb.axis(atoms, view)
        radii = msm.physchem.get_atomic_radius(
            system, selection=selected, definition="vdw"
        )
        radii = puw.get_value(radii, to_unit="nm")
        rows = {}
        for key, position in centers.items():
            displacement = xyz[selected] - position
            gaps = np.linalg.norm(displacement, axis=1) - radii
            index = int(np.argmin(gaps))
            clearance = float(gaps[index])
            direction = np.asarray(REFERENCE_RAYS[key])
            direction /= np.linalg.norm(direction)
            projection = np.maximum(0.0, displacement @ direction)
            ray_gaps = (
                np.linalg.norm(displacement - projection[:, None] * direction, axis=1)
                - radii
            )
            ray_index = int(np.argmin(ray_gaps))
            ray_fit = float(ray_gaps[ray_index])
            rows[key] = dict(
                clearance_nm=clearance,
                limiting_atom=keys[int(selected[index])],
                clearance_minus_probe_nm={
                    str(probe): clearance - probe / 10 for probe in PROBES
                },
                ray=dict(
                    direction=direction.tolist(),
                    clearance_minus_probe_nm={
                        str(probe): ray_fit - probe / 10 for probe in PROBES
                    },
                    certified_open={
                        str(probe): ray_fit - probe / 10 > 1e-10 for probe in PROBES
                    },
                    limiting_atom=keys[int(selected[ray_index])],
                    limiting_distance_along_ray_nm=float(projection[ray_index]),
                ),
            )
        views[view] = rows
    return dict(
        stage=stage,
        centers_nm={k: v.tolist() for k, v in centers.items()},
        steric_fit=views,
    )


def run(
    path,
    stage,
    backend,
    *,
    steric_only=False,
    dry_adjacency="positive_area",
    probes=PROBES,
):
    """Rebuild DFND for each occupancy and retain point, access and owner support."""
    import ackredit

    with ackredit.capture("3PGF paired mapped access") as capture, enm.attribution():
        source, atoms, nodes, _ = mb.prepare(path)
        full = mb.axis(atoms, "RSF")
        np.testing.assert_array_equal(full, np.arange(len(full)))
        reference = msm.extract(source, selection=full, structure_indices=0)
        anchors = _anchors(reference, atoms["S"])
        keys = _atom_keys(reference, full)
        system, refinement, parent, proposal = reference, None, None, None
        if stage != "reference":
            index = int(stage[-1])
            model = enm.AnisotropicNetworkModel(
                reference,
                selection=f"atom_index in {mb.axis(nodes, 'RSF').tolist()}",
                cutoff="12 angstrom",
                engine="vectorized",
                pbc=False,
            )
            retained = model.reduce(
                np.arange(len(nodes["R"])),
                environment_motion="relaxed",
                retain_environment=True,
            )
            sample = enm.sample_conformations(retained, **mb.SAMPLING)
            np.testing.assert_array_equal(sample.atom_indices, full)
            np.testing.assert_array_equal(sample.parents, [-1, 0, 0])
            parent, proposal = int(sample.parents[index]), sample.proposal_history
            system = msm.extract(sample.molecular_system, structure_indices=index)
            if stage.startswith("relaxed"):
                system, refinement = observations.relax(reference, system)
        centers, transfer = _transfer_centers(reference, system, atoms, anchors)
        if steric_only:
            result = _steric_fit(system, atoms, keys, centers, stage)
        else:
            result = _measure(
                system, atoms, keys, centers, stage, backend, dry_adjacency, probes
            )
        mb.credit_sources()
    return dict(
        source_sha256=mb.SOURCE,
        backend=None if steric_only else backend,
        dry_adjacency=None if steric_only else dry_adjacency,
        parent_structure_index=parent,
        proposal_history=proposal,
        relaxation=refinement,
        centers_definition={k: [keys[i] for i in ids] for k, ids in anchors.items()},
        center_transfer=transfer,
        coordinates_sha256=sha256(mb.coordinates(system).tobytes()).hexdigest(),
        values=result,
        versions=dict(
            elastnetmt=enm.__version__, molsysmt=msm.__version__, topomt=tpm.__version__
        ),
        attribution=capture.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument(
        "--stage",
        choices=("reference", "proposal-1", "proposal-2", "relaxed-1", "relaxed-2"),
        default="reference",
    )
    parser.add_argument("--backend", choices=("python", "rust"), default="rust")
    parser.add_argument(
        "--dry-adjacency", choices=("positive_area", "face"), default="positive_area"
    )
    parser.add_argument("--probe", type=float, choices=PROBES, action="append")
    parser.add_argument("--steric-only", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            run(
                args.path,
                args.stage,
                args.backend,
                steric_only=args.steric_only,
                dry_adjacency=args.dry_adjacency,
                probes=args.probe or PROBES,
            ),
            allow_nan=False,
            indent=2,
        )
    )
