"""Replay paired access witnesses and sealed pocket localization controls."""

import json
from pathlib import Path

import elastnetmt as enm
from devtools import blind_pocket_pilot as pilot

ROOT = Path(__file__).parents[1] / "devguide/validation"


def _access(observation, probe):
    """Keep a failed straight ray distinct from evidence of enclosure."""
    ray = observation["ray"]
    if observation["clearance_minus_probe_nm"][probe] < 0:
        return "excluded"
    if ray["certified_open"][probe] and ray["clearance_minus_probe_nm"][probe] > 0:
        return "open"
    return "unknown"


def paired_access(records):
    """Join the two stages on the original retained structure and its parent."""
    out = []
    root = records["reference"]
    history = records["proposal-1"]["proposal_history"]
    if [r["structure_index"] for r in history] != [1, 2]:
        raise ValueError("Unexpected retained structure axis")
    lineage = [-1] + [r["parent_structure_index"] for r in history]
    for stage in ("proposal", "relaxed"):
        for i in (1, 2):
            label = f"{stage}-{i}"
            row = records[label]
            if (
                row["proposal_history"] != history
                or row["source_sha256"] != root["source_sha256"]
                or row["centers_definition"] != root["centers_definition"]
                or row["values"]["stage"] != label
                or row["parent_structure_index"] != lineage[i]
            ):
                raise ValueError("Mismatched structure, transfer or proposal identity")
    for ring in ("1", "2"):
        for probe in ("1.0", "1.4"):

            def observations(stage, view):
                sources = [root, records[stage + "-1"], records[stage + "-2"]]
                return {
                    i: _access(r["values"]["steric_fit"][view][ring], probe)
                    for i, r in enumerate(sources)
                }

            for before, after in (
                (("proposal", "R"), ("proposal", "RF")),
                (("relaxed", "R"), ("relaxed", "RF")),
                (("proposal", "R"), ("relaxed", "R")),
                (("proposal", "RF"), ("relaxed", "RF")),
            ):
                left, right = (observations(*v) for v in (before, after))
                if "excluded" in {*left.values(), *right.values()}:
                    raise ValueError("A free center is required for this comparison")
                pair = enm.compare_sampled_access(lineage, left, right)
                out.append(
                    dict(
                        ring=ring,
                        probe_angstrom=probe,
                        first=list(before),
                        second=list(after),
                        counts=pair["counts"],
                        persistence=pair["persistence"],
                        difference_bounds=pair["difference_bounds"],
                        paired_coverage=pair["paired_coverage"],
                    )
                )
            for view in ("RS", "RSF"):
                for stage in ("proposal", "relaxed"):
                    if set(observations(stage, view).values()) != {"excluded"}:
                        raise ValueError("Unexpected sugar occupancy control")
    return out


def qualify(rows, criteria):
    """Apply both frozen thresholds to each ligand-deleted holo candidate."""
    ranks = list(range(1, min(criteria["top"], rows["all_ranked_candidates"]) + 1))
    selected = [r for r in rows["result_rows"] if r["rank"] <= criteria["top"]]
    if [r["rank"] for r in selected] != ranks:
        raise ValueError("Incomplete top ranks in holo control")
    distances = {
        r["rank"]
        for r in selected
        if r["distance_angstrom"] <= criteria["centroid_angstrom"]
    }
    walls = {
        r["rank"]
        for r in selected
        if r["lining_jaccard"] >= criteria["min_lining_jaccard"]
    }
    return dict(
        centroid_ranks=sorted(distances),
        lining_ranks=sorted(walls),
        qualified_ranks=sorted(distances & walls),
    )


def localization(folder):
    """Verify the seal and the paired truth bytes before reproducing each score."""
    seal_path = folder / "2026-12-31-pocket-pilot-seal.json"
    score_path = folder / "2026-12-31-pocket-pilot-score.json"
    sealed = json.loads(seal_path.read_text())
    scored = json.loads(score_path.read_text())
    if (
        not sealed["frozen_before_holo_opened"]
        or pilot._digest(seal_path) != scored["sealed_manifest_sha256"]
        or set(sealed["selected"]) != set(scored["measured_targets"])
        or set(sealed["selected"]) != set(sealed["sealed_predictions"])
    ):
        raise ValueError("Panel differs from the sealed target list")
    out = {}
    for code in sealed["selected"]:
        receipt = sealed["sealed_predictions"][code]
        panel = scored["measured_targets"][code]
        prediction = folder / f"2026-12-31-pocket-prediction-{code}.json"
        truth = folder / f"2026-12-31-pocket-reference-{code}.json"
        if (
            truth.name != panel["truth_file"]
            or pilot._digest(truth) != panel["truth_sha256"]
        ):
            raise ValueError("Reference identity changed")
        result = pilot._sealed_score(prediction, receipt["sha256"], truth)
        payload = json.loads(prediction.read_text())
        if result != panel["scores"] or payload["apo_sha256"] != receipt["apo_sha256"]:
            raise ValueError("Score or apo identity changed")
        diagnostic = qualify(
            panel["post_unblind_holo_geometry_only"], payload["criteria"]
        )
        out[code] = dict(
            apo={k: v["status"] for k, v in result.items()}, holo=diagnostic
        )
    return dict(
        seal_sha256=pilot._digest(seal_path),
        score_sha256=pilot._digest(score_path),
        targets=out,
        all_holo_sites_recovered=bool(out)
        and all(row["holo"]["qualified_ranks"] for row in out.values()),
    )


def run():
    path = ROOT / "2026-12-31-mbp-mapped-fit.json"
    return dict(
        fit_sha256=pilot._digest(path),
        paired_ray_witnesses=paired_access(json.loads(path.read_text())),
        localization=localization(ROOT),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
