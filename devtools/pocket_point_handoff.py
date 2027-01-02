"""Replay strict TopoMT point observations on a synthetic sampled tree."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import ackredit
import molsysmt as msm
import numpy as np
import topomt

import elastnetmt as enm
from devtools import blind_pocket_pilot as pilot
from devtools import branching_pocket as chamber
from elastnetmt import pyunitwizard as puw


def _system(path, xyz):
    lines = [
        f"HETATM{i:5d}  C   UNK A{i:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  "
        for i, (x, y, z) in enumerate(xyz, start=1)
    ]
    path.write_text("\n".join([*lines, "END", ""]))
    return msm.convert(path, to_form="molsysmt.MolSys")


def _measure(system):
    probe = puw.quantity(pilot.PROBE, "angstrom")
    radii = msm.physchem.get_atomic_radius(system, element="atom", definition="vdw")
    axis = [(str(i), "sphere") for i in range(msm.get(system, n_atoms=True))]
    candidates = pilot._rank(pilot._candidates(system, radii, axis, 0))
    truth = dict(
        status="measured",
        centroid_angstrom=[0.0] * 3,
        lining=axis[:24],
        common_lining_axis=axis,
    )
    criteria = dict(
        top=pilot.TOP,
        centroid_angstrom=pilot.DISTANCE,
        min_lining_jaccard=pilot.JACCARD,
    )
    localization = pilot._score_candidates(candidates, truth, criteria)

    topography = topomt.get_topography(
        system,
        method="dfnd",
        structure_indices=0,
        probe_radius=probe,
        connectivity_policy="shared_faces",
        backend="python",
        workers=1,
    )
    profile = topography.get_probe_access_profile(
        puw.quantity([0, 0, 0], "nm"), backend="python"
    )
    [row] = profile["samples"]
    return dict(
        hull=profile["hull"],
        fit=row["fit"],
        route=row["access"],
        reason=row["reason"],
        openings=None if row["openings"] is None else len(row["openings"]),
        component_key=row["component_key"],
        result_key=row["result_key"],
        fit_limit_interval_nm=[
            float(puw.get_value(bound, to_unit="nm"))
            for bound in profile["fit_limit_interval"]
        ],
        localization=localization,
    )


def _fixtures():
    geometry = chamber._geometry()[:, :24]
    outside = [8, 1.3, 0.6]
    return {
        "closed_caps": np.vstack((geometry[0], outside)),
        "open_cap": np.vstack((geometry[1], outside)),
        "occupied_point": np.vstack((geometry[1], np.zeros(3))),
        "closed_and_occupied": np.vstack((geometry[0], np.zeros(3))),
    }


def _replay(fixtures):
    with (
        ackredit.capture("Strict DFND point-access handoff") as cap,
        TemporaryDirectory() as tmp,
    ):
        points = {
            name: _measure(_system(Path(tmp, f"{name}.pdb"), xyz))
            for name, xyz in fixtures.items()
        }
    return points, cap.attribution.to_dict()


def run():
    fixtures = _fixtures()
    fixtures.pop("closed_and_occupied")
    points, attribution = _replay(fixtures)
    for name, expected in {"closed_caps": "enclosed", "open_cap": "open"}.items():
        if points[name]["route"] != expected or points[name]["fit"] != "free":
            raise ValueError(f"Unexpected {name} observation {points[name]}")
    occupied = points["occupied_point"]
    if occupied["fit"] != "overlap" or occupied["route"] != "excluded":
        raise ValueError(f"Expected a blocked point {points['occupied_point']}")

    proposal = [
        "closed_caps",
        "closed_caps",
        "occupied_point",
        "open_cap",
        "closed_caps",
    ]
    final = ["closed_caps", "open_cap", "occupied_point", "open_cap", None]
    stages = {}
    for stage, names in (("proposal", proposal), ("final", final)):
        # Exclusion resolves the existence of access even without a route assignment.
        stages[stage] = {
            index: "open" if points[name]["route"] == "open" else "closed"
            for index, name in enumerate(names)
            if name is not None
        }
    paired = enm.compare_sampled_access(
        chamber._PARENTS, stages["proposal"], stages["final"]
    )
    if paired["counts"]["gained"] != 1 or paired["paired_coverage"] != 0.75:
        raise ValueError(
            "Synthetic stage observations did not join on the expected branches"
        )
    return dict(
        probe_angstrom=pilot.PROBE,
        parents=chamber._PARENTS,
        points=points,
        proposal=proposal,
        final=final,
        paired=paired,
        attribution=attribution,
    )


def factorial():
    """Cross the same two cap positions and the same two obstacle positions."""
    points, attribution = _replay(_fixtures())
    expected = {
        "closed_caps": ("free", "enclosed", 0),
        "open_cap": ("free", "open", 1),
        "occupied_point": ("overlap", "excluded", None),
        "closed_and_occupied": ("overlap", "excluded", None),
    }
    for name, signature in expected.items():
        row = points[name]
        if (row["fit"], row["route"], row["openings"]) != signature:
            raise ValueError(f"The known {name} control did not reproduce")
    return dict(
        probe_angstrom=pilot.PROBE,
        points=points,
        attribution=attribution,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--factorial", action="store_true")
    result = factorial() if parser.parse_args().factorial else run()
    print(json.dumps(result, indent=2, allow_nan=False))
