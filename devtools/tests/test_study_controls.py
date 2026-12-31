"""Offline checks for mapped observations and retained calibration outcomes."""

import json

import numpy as np
import pytest

from devtools import pocket_controls as pockets
from devtools import representation_controls as comparisons


def saved(name):
    return json.loads((pockets.ROOT / f"2026-12-31-{name}.json").read_text())


def test_sealed_panel_holo_control_distinguishes_lining_from_center():
    result = pockets.run()
    assert result == saved("paired-access")
    assert not result["localization"]["all_holo_sites_recovered"]
    for target in result["localization"]["targets"].values():
        assert target["holo"] == dict(
            centroid_ranks=[1], lining_ranks=[], qualified_ranks=[]
        )
    assert len(result["paired_ray_witnesses"]) == 16
    for pair in result["paired_ray_witnesses"]:
        assert pair["counts"]["both_open"] == 2
        assert pair["difference_bounds"] == [0, 0]


def test_holo_positive_requires_both_criteria_on_the_same_candidate():
    records = dict(
        all_ranked_candidates=2,
        result_rows=[
            dict(rank=1, distance_angstrom=3, lining_jaccard=0.1),
            dict(rank=2, distance_angstrom=7, lining_jaccard=0.5),
        ],
    )
    criteria = dict(top=3, centroid_angstrom=5, min_lining_jaccard=0.3)
    assert not pockets.qualify(records, criteria)["qualified_ranks"]
    records["result_rows"][1]["distance_angstrom"] = 5
    assert pockets.qualify(records, criteria)["qualified_ranks"] == [2]
    records["result_rows"].pop()
    with pytest.raises(ValueError, match="Incomplete"):
        pockets.qualify(records, criteria)


def test_missing_ray_is_not_a_closure_and_wrong_parent_is_rejected():
    data = saved("mbp-mapped-fit")
    data["relaxed-1"]["values"]["steric_fit"]["RF"]["1"]["ray"]["certified_open"][
        "1.4"
    ] = False
    pairs = pockets.paired_access(dict(reversed(list(data.items()))))
    partial = [x for x in pairs if x["paired_coverage"] != 1]
    assert len(partial) == 2
    for pair in partial:
        assert pair["persistence"] == dict(retained=1, lost=0, unresolved=1)
        assert pair["difference_bounds"] == [-0.5, 0]
    data["relaxed-1"]["parent_structure_index"] = 1
    with pytest.raises(ValueError, match="identity"):
        pockets.paired_access(data)


def test_weighted_control_and_mode_coordinates_keep_source_and_reference():
    result = saved("mbp-mode-projection")
    archive = saved("mbp-remote-projection")
    for key in (
        "structure_hashes",
        "route_residues",
        "route_evidence",
        "geometry_and_work",
    ):
        assert result[key] == archive[key]
    control = result["synthetic_landscapemt_control"]["unresolved_control"]
    assert control["source_indices"] == {"open": [[0, 21]], "closed": [[0, 10]]}
    assert control["input_by_source"]["37"] == [0.5, 2]
    np.testing.assert_allclose(control["bounds"], [1 / 6, 3 / 6])
    assert control["open_given_assigned"] == 0.25
    assert control["open_minus_closed_kT"] == pytest.approx(np.log(3))
    modes = result["projection"]["anm"]
    assert modes["matched_atoms"] == len(result["projection"]["matched_residues"])
    assert modes["calibration"] == ["1OMP", "1ANF"]
    transition = np.array(modes["amplitudes_angstrom"]["1ANF"])
    for key, values in modes["amplitudes_angstrom"].items():
        assert modes["modal_closure"][key] == pytest.approx(
            transition @ values / (transition @ transition)
        )


def test_calibration_reuses_measured_panels_without_pooling_units():
    panel = comparisons.run()
    assert panel == saved("representation-controls")
    rows = panel["rows"]
    assert len(rows) == 39
    assert {r["family"] for r in rows} == {"MBP", "AdK", "PDZ3", "TcTIM"}
    assert all(v >= 0 for row in rows for v in row["errors"].values())

    def closest(case, law, metric):
        (errors,) = [
            r["errors"]
            for r in rows
            if (r["case"], r["law"], r["metric"]) == (case, law, metric)
        ]
        return min(errors, key=errors.get)

    assert closest("3PGF", "anm12", "domains_with_maltose") == "binary"
    assert closest("3PGF", "anm12", "interface_with_maltose") == "ca"
    assert closest("T-2F", "ca", "cycle_error") == "backbone"
    assert closest("T-2F", "ca", "max_variant_error") == "alpha"
