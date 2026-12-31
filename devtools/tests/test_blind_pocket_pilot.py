import json

import pytest

from devtools.blind_pocket_pilot import ARMS, _digest, _sealed_score, score


def _prediction(*candidates):
    return dict(
        apo_sha256="apo",
        criteria={"top": 3, "centroid_angstrom": 5.0, "min_lining_jaccard": 0.30},
        arms={arm: {"candidates": candidates} for arm in ARMS},
    )


def _candidate(x, *residues):
    return {"centroid_angstrom": [x, 0, 0], "lining": [[r, "ALA"] for r in residues]}


def test_localization_needs_both_thresholds_on_one_top_three_site():
    truth = {
        **_candidate(0, "1", "2", "3"),
        "common_lining_axis": [["1", "ALA"], ["2", "ALA"], ["3", "ALA"], ["4", "ALA"]],
        "apo_sha256": "apo",
        "status": "measured",
    }
    prediction = _prediction(
        _candidate(4, "4"),
        _candidate(6, "1", "2", "3"),
        _candidate(4.5, "4"),
        _candidate(4.9, "1", "2", "3"),
    )
    assert {row["status"] for row in score(prediction, truth).values()} == {"miss"}
    site = _candidate(5.0, "1", "3", "33")
    hit = _prediction(site)
    result = score(hit, truth)["mixed"]
    assert result["status"] == "hit"
    assert result["hits"][0]["lining_jaccard"] == 2 / 3
    hit["criteria"]["centroid_angstrom"] = 4.9
    assert score(hit, truth)["mixed"]["status"] == "miss"


def test_sealed_pocket_score_checks_prediction_bytes(tmp_path):
    prediction = tmp_path / "prediction.json"
    truth = tmp_path / "truth.json"
    prediction.write_text(json.dumps(_prediction()))
    digest = _digest(prediction)
    truth.write_text(json.dumps({"apo_sha256": "apo", "status": "unavailable"}))
    assert (
        _sealed_score(prediction, digest, truth)["static"]["status"]
        == "unavailable_reference"
    )
    prediction.write_text(prediction.read_text() + "\n")
    with pytest.raises(ValueError, match="sealed receipt"):
        _sealed_score(prediction, digest, truth)
