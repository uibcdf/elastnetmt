"""Measure localization and point clearance independently in T4 lysozyme."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np
import topomt

import elastnetmt as enm
from devtools import blind_pocket_pilot as pilot
from devtools.representation_inputs import HASHES, read_structure
from elastnetmt import pyunitwizard as puw

PROTEIN = 'group_type=="amino acid"'
LIGAND = 'group_name=="BNZ"'
CODES = ("181L", "1L83")
CRITERIA = dict(
    top=pilot.TOP,
    centroid_angstrom=pilot.DISTANCE,
    min_lining_jaccard=pilot.JACCARD,
    probe_angstrom=pilot.PROBE,
    dedup_angstrom=pilot.DEDUP_DISTANCE,
    dedup_lining_jaccard=pilot.DEDUP_JACCARD,
    connectivity_policy="local_capacity",
    reference_contact_angstrom=4.5,
)


def _angstrom(q):
    return np.asarray(puw.get_value(q, to_unit="angstrom"), dtype=float)


def _rank(system):
    axis = pilot._residue_axis(system)
    radii = msm.physchem.get_atomic_radius(system, definition="vdw")
    candidates = pilot._rank(pilot._candidates(system, radii, axis, 0))
    return candidates, radii


def _truth(system, selection=LIGAND, expected_atoms=6):
    ligand = msm.select(system, selection=selection)
    if (
        len(ligand) != expected_atoms
        or len(set(msm.get(system, element="atom", selection=ligand, group_index=True)))
        != 1
    ):
        raise ValueError(f"Expected one ligand group with {expected_atoms} heavy atoms")
    center = msm.structure.get_center(system, selection=ligand, structure_indices=0)
    receptor = np.asarray(msm.select(system, selection=PROTEIN))
    distances = msm.structure.get_distances(
        system,
        selection=receptor,
        selection_2=ligand,
        structure_indices=0,
        pbc=False,
        parallel=False,
    )
    near = _angstrom(distances)[0].min(axis=1) <= CRITERIA["reference_contact_angstrom"]
    axis = pilot._residue_axis(system)
    wall = sorted({axis[i] for i in receptor[near]})
    return dict(
        status="measured",
        centroid_angstrom=_angstrom(center).reshape(3).tolist(),
        lining=wall,
        common_lining_axis=sorted({axis[i] for i in receptor}),
    )


def _condition(system, ranked, radii, truth):
    scored = pilot._score_candidates(ranked, truth, CRITERIA)
    center = puw.quantity(np.array(truth["centroid_angstrom"])[None, None], "angstrom")
    d = msm.structure.get_distances(
        system,
        molecular_system_2=center,
        structure_indices=0,
        structure_indices_2=0,
        pbc=False,
        parallel=False,
    )
    distances = _angstrom(d)[0, :, 0]
    radius = _angstrom(radii).reshape(-1)
    if distances.shape != radius.shape:
        raise ValueError("Expected one radius per heavy atom")
    margin = float(np.min(distances - radius) - pilot.PROBE)
    evidence = enm.evaluate_pocket_localization(
        scored["hits"],
        top_k=pilot.TOP,
        distance_tolerance=puw.quantity(pilot.DISTANCE, "angstrom"),
        min_lining_jaccard=pilot.JACCARD,
        center_margin=puw.quantity(margin, "angstrom"),
    )
    if evidence["localization"] != scored["status"]:
        raise ValueError("Localization differs from the frozen pilot")
    return dict(
        **evidence,
        available_candidates=scored["available_candidates"],
        evaluated=scored["hits"],
        candidates=ranked[: pilot.TOP],
    )


def run(directory):
    systems = {}
    with (
        ackredit.capture("T4 lysozyme frozen occupancy controls") as cap,
        enm.attribution(),
    ):
        for code in CODES:
            source = read_structure(directory, code)
            full = msm.extract(
                source,
                selection=f'chain_id=="A" and atom_type not in ["H","D"] and ({PROTEIN} or {LIGAND})',
            )
            deleted = msm.extract(full, selection=PROTEIN)
            # Freeze both rankings before exposing the benzene reference.
            inputs = {"deleted": deleted, "retained": full}
            ranked = {state: _rank(system) for state, system in inputs.items()}
            truth = _truth(full)
            conditions = {
                state: _condition(system, *ranked[state], truth)
                for state, system in inputs.items()
            }
            del truth["common_lining_axis"]
            systems[code] = dict(
                sha256=HASHES[code], truth=truth, conditions=conditions
            )
    return dict(
        systems=systems,
        criteria=CRITERIA,
        versions={m.__name__: m.__version__ for m in (msm, enm, topomt, np, ackredit)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
