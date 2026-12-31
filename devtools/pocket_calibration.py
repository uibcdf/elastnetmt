"""Calibrate the frozen static detector on independent geometric controls."""

import json
from hashlib import sha256

import ackredit
import molsysmt as msm
import numpy as np
import topomt

from devtools import blind_pocket_pilot as pilot
from devtools import branching_pocket as chamber
from elastnetmt import pyunitwizard as puw


def _fixtures():
    positive = chamber._geometry()[1]
    yield "open", positive, np.arange(48), True
    yield "absent", positive[24:], np.arange(24, 48), False
    yield "occupied", np.vstack((positive, np.zeros(3))), np.arange(49), False


def _measure(xyz, indices, criteria):
    raw = msm.convert(puw.quantity(xyz[None], "angstrom"), to_form="molsysmt.MolSys")
    radii = puw.quantity(np.full(len(xyz), chamber._RADIUS), "angstrom")
    keys = [(str(i), "sphere") for i in range(49)]
    axis = [keys[i] for i in indices]
    candidates = pilot._rank(pilot._candidates(raw, radii, axis, 0))
    truth = dict(
        status="measured",
        centroid_angstrom=[0.0] * 3,
        lining=keys[:24],
        common_lining_axis=keys,
    )
    score = pilot._score_candidates(candidates, truth, criteria)
    # Diagnose the known point after scoring. The blind ranking never sees it.
    centers = puw.quantity(np.zeros((1, 1, 3)), "angstrom")
    distances = msm.structure.get_distances(
        raw,
        molecular_system_2=centers,
        structure_indices=0,
        structure_indices_2=0,
        pbc=False,
        parallel=False,
    )
    margin = float(
        np.min(puw.get_value(distances, to_unit="angstrom"))
        - chamber._RADIUS
        - pilot.PROBE
    )
    return dict(candidates=candidates, score=score, center_margin_angstrom=margin)


def run():
    criteria = dict(
        top=pilot.TOP,
        centroid_angstrom=pilot.DISTANCE,
        min_lining_jaccard=pilot.JACCARD,
        probe_angstrom=pilot.PROBE,
        dedup_angstrom=pilot.DEDUP_DISTANCE,
        dedup_lining_jaccard=pilot.DEDUP_JACCARD,
        connectivity_policy="local_capacity",
    )
    cases = {}
    with ackredit.capture("Static blind localization controls") as cap:
        for name, xyz, indices, expected in _fixtures():
            result = _measure(xyz, indices, criteria)
            cases[name] = dict(
                coordinates_sha256=sha256(xyz.astype("<f8").tobytes()).hexdigest(),
                expected_localization=expected,
                agreement=(result["score"]["status"] == "hit") == expected,
                **result,
            )
    return dict(
        criteria=criteria,
        atom_radius_angstrom=chamber._RADIUS,
        cases=cases,
        versions={m.__name__: m.__version__ for m in (msm, topomt, ackredit, np)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
