"""Match the 1HCK probe's global wet feature to the known ATP site."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np
import topomt

import elastnetmt as enm
from devtools import atp_access as prior
from devtools import blind_pocket_pilot as pilot


def _emit(stage, **row):
    print(json.dumps(dict(stage=stage, **row), allow_nan=False), flush=True)


def run(directory, *, point_only=False):
    controls = prior.controls
    with ackredit.capture("ATP point owner and physical walls") as cap:
        source, info = prior.panel.prepare(directory, "1HCK")
        system = msm.extract(source, selection=controls.PROTEIN)
        rank, radii = controls._rank(system)
        truth = controls._truth(source, prior.panel.PARTNER, 31)
        local = controls._condition(system, rank, radii, truth)
        with ackredit.capture("Shared-face point") as point_cap:
            point, topo = prior._probe(
                system, radii, truth["centroid_angstrom"], return_capture=True
            )
        owner = point["feature_id"]
        _emit(
            "point",
            input=info,
            feature_id=owner,
            component_key=point["component_key"],
            old_ranked_rows=local["evaluated"],
            point_access=point["access"],
            ray=point["ray"],
            attribution=point_cap.attribution.to_dict(),
            versions=dict(topomt=topomt.__version__, molsysmt=msm.__version__),
        )
        if owner is None:
            return
        feature = topo.get_feature_by_id(owner)
        axis = pilot._residue_axis(system)
        target = set(map(tuple, truth["lining"]))
        carriers = sorted(map(int, feature.atom_indices))
        lining = {tuple(axis[i]) for i in carriers}
        nearest = controls._angstrom(feature.center)
        distance = float(np.linalg.norm(nearest - truth["centroid_angstrom"]))
        _emit(
            "carrier",
            component_key=feature.component_key,
            atoms=carriers,
            topological_center_distance_angstrom=distance,
            carrier_jaccard=len(lining & target) / len(lining | target),
        )
        if point_only:
            return
        support = topo.get_feature_atom_contacts(owner)
        if support["component_key"] != point["component_key"]:
            raise ValueError("Different wet feature support")
        wall = sorted({tuple(axis[i]) for i in support["wall_atom_indices"]})
        lining = set(wall)
        jaccard = len(lining & target) / len(lining | target)
        local_overlap = []
        for candidate in rank:
            other = set(map(tuple, candidate["lining"]))
            local_overlap.append(len(other & lining) / len(other | lining))
        _emit(
            "wall",
            component_key=point["component_key"],
            atoms=support["wall_atom_indices"],
            site_jaccard=jaccard,
            feature_type=feature.feature_type,
            best_local_rank=int(np.argmax(local_overlap)) + 1,
            best_local_jaccard=max(local_overlap),
        )
        volume = topo.get_feature_center_volume(owner, include_centroid=True)
        if volume["component_key"] != point["component_key"]:
            raise ValueError("Different volume feature")
        centroid = volume["centroid"]
        if centroid["coordinates"] is None:
            _emit("centroid", status=centroid["status"], matches_without_rank=None)
        else:
            value = controls._angstrom(centroid["coordinates"]).reshape(3)
            distance = float(np.linalg.norm(value - truth["centroid_angstrom"]))
            criterion = enm.evaluate_pocket_localization(
                [dict(rank=1, distance_angstrom=distance, lining_jaccard=jaccard)],
                access_state=point["access"],
            )
            _emit(
                "centroid",
                status=centroid["status"],
                position_angstrom=value.tolist(),
                distance_angstrom=distance,
                matches_without_rank=criterion["first_rank"] is not None,
            )
    _emit("attribution", credit=cap.attribution.to_dict())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--point-only", action="store_true")
    args = parser.parse_args()
    run(args.directory, point_only=args.point_only)
