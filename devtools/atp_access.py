"""Check static candidate ranking and shared-face access separately for 1HCK."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np
import topomt

import elastnetmt as enm
from devtools import benzene_pocket_controls as controls
from devtools import ligand_transfer as panel
from elastnetmt import pyunitwizard as puw

PROBE = controls.CRITERIA["probe_angstrom"]


def _witness(displacements, radii):
    """Try fixed half-lines through the same spheres, independently of DFND."""
    count = 4096
    z = 1 - 2 * (np.arange(count) + 0.5) / count
    xy = np.sqrt(1 - z * z)
    angle = np.arange(count) * np.pi * (3 - np.sqrt(5))
    directions = np.column_stack((xy * np.cos(angle), xy * np.sin(angle), z))
    # Test entire half-lines. A failed direction does not rule out other paths.
    r2 = np.einsum("ij,ij->i", displacements, displacements)
    best = -np.inf
    for start in range(0, count, 128):
        block = directions[start : start + 128]
        t = np.maximum(displacements @ block.T, 0)
        surface = np.sqrt(np.maximum(r2[:, None] - t * t, 0)) - radii[:, None]
        clearance = surface.min(axis=0)
        if clearance.max() > best:
            best = float(clearance.max())
            direction = block[np.argmax(clearance)]
    t = np.maximum(displacements @ direction, 0)
    margin = float(
        np.min(np.linalg.norm(displacements - t[:, None] * direction, axis=1) - radii)
        - PROBE
    )
    np.testing.assert_allclose(margin, best - PROBE, atol=1e-10)
    return dict(
        directions=count,
        direction=direction.tolist(),
        margin_angstrom=margin,
        open_witness=margin > 1e-10,
    )


def _probe(system, radii, center, *, return_capture=False):
    capture = topomt.get_topography(
        system,
        method="dfnd",
        structure_indices=0,
        hydrogen_policy="include",
        probe_radius=puw.quantity(PROBE, "angstrom"),
        connectivity_policy="shared_faces",
        dry_adjacency="face",
        min_size=0,
        workers=1,
        backend="rust",
    )
    xyz = controls._angstrom(msm.get(system, coordinates=True, structure_indices=0))[0]
    radius = controls._angstrom(radii).reshape(-1)
    atoms = capture.dfnd.mesh.atoms
    np.testing.assert_array_equal(atoms.index_map, np.arange(len(xyz)))
    np.testing.assert_allclose(10 * atoms.coords, xyz, atol=1e-12, rtol=0)
    np.testing.assert_allclose(10 * atoms.radii, radius, atol=1e-12, rtol=0)
    witness = _witness(xyz - center, radius)
    profile = capture.get_probe_access_profile(
        puw.quantity(center, "angstrom"), backend="rust"
    )
    [point] = profile["samples"]
    np.testing.assert_allclose(float(controls._angstrom(point["probe_radius"])), PROBE)
    measured = dict(
        hull=profile["hull"],
        fit=point["fit"],
        access=point["access"],
        reason=point["reason"],
        component_key=point["component_key"],
        feature_id=point["feature_id"],
        openings=point["openings"],
        result_key=point["result_key"],
        ray=witness,
    )
    return (measured, capture) if return_capture else measured


def run(directory):
    with (
        ackredit.capture("ATP point access and localization") as cap,
        enm.attribution(),
    ):
        source, settings = panel.prepare(directory, "1HCK")
        inputs = dict(
            deleted=msm.extract(source, selection=controls.PROTEIN), retained=source
        )
        ranked = {state: controls._rank(system) for state, system in inputs.items()}
        truth = controls._truth(source, panel.PARTNER, 31)
        cases = {}
        for state, system in inputs.items():
            candidates, radii = ranked[state]
            local = controls._condition(system, candidates, radii, truth)
            point = _probe(system, radii, truth["centroid_angstrom"])
            status = (
                point["access"] if point["access"] in ("open", "closed") else "unknown"
            )
            result = enm.evaluate_pocket_localization(
                local["evaluated"],
                center_margin=puw.quantity(local["center_margin_angstrom"], "angstrom"),
                access_state=status,
            )
            cases[state] = dict(
                localization=result,
                probe=point,
                sites=local["available_candidates"],
                ranked_rows=local["evaluated"],
            )
        del truth["common_lining_axis"]
    return dict(
        pdb="1HCK",
        input=settings,
        truth=truth,
        criteria=controls.CRITERIA,
        views=cases,
        access_policy=dict(
            connectivity_policy="shared_faces", dry_adjacency="face", min_size=0
        ),
        versions={m.__name__: m.__version__ for m in (msm, topomt, enm, np, ackredit)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
