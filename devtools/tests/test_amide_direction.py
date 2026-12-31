"""NH-R5 geometric limits, mapped source axes, offline scoring and credit."""

import csv
from copy import deepcopy

import numpy as np
import pytest
from pyunitwizard.record import RecordError

from devtools import amide_direction as study
from devtools import amide_direction_score as score
from devtools import amide_free as free


def test_prescribed_turns_match_finite_fits():
    saved = score.read()["controls"]
    current = study.controls()
    for name, angles in [("triplet", [0, 0, 55, 35]), ("fixed", [0, 35, 55, 15])]:
        np.testing.assert_allclose(
            current[name], score.degrees("synthetic", saved, name), atol=1e-6, rtol=0
        )
        np.testing.assert_allclose(np.ravel(current[name]), angles, atol=1e-6, rtol=0)


def test_directed_error_and_invalid_directions():
    x = np.array([1, 0, 0])
    np.testing.assert_allclose(
        study.error(x, np.array([x, -x, [0, 0, 1]])), [0, 180, 90]
    )
    source = study.Structures(
        coordinates=study.puw.quantity(np.zeros((1, 2, 3)), "angstrom")
    )
    with pytest.raises(ValueError, match="Undefined direction"):
        study.vectors(source, np.array([[0, 1]]))


def test_hydrogens_join_by_group_and_require_one_hit():
    pairs = study.pair_hydrogens([9, 2], [40, 23], [101, 79, 58], [2, 7, 9])
    np.testing.assert_array_equal(pairs, [[40, 58], [23, 101]])
    for groups in ([2, 7, 7], [9, 9, 2]):
        with pytest.raises(ValueError, match="amide H"):
            study.pair_hydrogens([9, 2], [40, 23], [101, 79, 58], groups)


def test_direction_replay_preserves_site_and_structure_axes():
    data = score.read()
    table, primary = score.summarize(data)
    with study.BASE.with_suffix(".csv").open(newline="") as source:
        assert list(csv.DictReader(source)) == [
            {k: str(v) for k, v in row.items()} for row in table
        ]
    all_rows = [r for r in table if r["region"] == "all"]
    assert sum(r["sites"] for r in all_rows) == 569
    assert sum(r["targets"] for r in all_rows) == 104
    assert sum(r["targets"] * r["sites"] for r in all_rows) == 9981
    for row in all_rows:
        assert row["whole_gain"] > 0 and row["interior_gain"] > 0
        assert row["sites"] == sum(
            r["sites"]
            for r in table
            if r["code"] == row["code"] and r["region"] != "all"
        )
    assert primary["all"]["whole"] == pytest.approx(17.52296, abs=5e-6)
    assert primary["all"]["triplet"] == pytest.approx(9.43117, abs=5e-6)
    assert primary["terminal"]["triplet"] > primary["internal"]["triplet"]
    assert (
        next(r for r in table if r["code"] == "2JUO" and r["region"] == "terminal")[
            "interior_gain"
        ]
        < 0
    )


def test_shifted_construct_uses_residue_positions_for_the_terminal_mask():
    data = score.read()
    code = "2L6B"
    sample = data["panel"][code]
    case = free.panel()[code]
    mapping = study.mappings()[code]
    positions = np.array(sample["positions"])
    expected = (positions < case["begin"] + 5) | (positions > case["end"] - 5)
    row = list(score.rows(code, sample, case, mapping))[1]
    assert row["sites"] == expected.sum() == 8
    np.testing.assert_allclose(
        row["triplet"],
        np.mean(score.degrees(code, sample["errors"], "triplet")[:, expected]),
    )
    for field in ("pairs", "positions", "structure_indices"):
        changed = deepcopy(sample)
        changed[field].pop()
        with pytest.raises(ValueError, match="axis"):
            list(score.rows(code, changed, case, mapping))
    values = score.degrees(code, sample["errors"], "whole").copy()
    values[2, 1] = 182.0
    sample["errors"].update(study.archive_errors(code, {"whole": values}))
    with pytest.raises(ValueError, match="angular errors"):
        list(score.rows(code, sample, case, mapping))


def test_angle_units_and_semantics_survive_a_different_policy():
    with study.puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        records = study.archive_errors("synthetic", study.controls())
        read = score.degrees("synthetic", records, "triplet")
        np.testing.assert_allclose(read.ravel(), [0, 0, 55, 35], atol=1e-6)
        with pytest.raises(RecordError):
            score.degrees("2LZJ", records, "triplet")
        radians = study.data.quantity(
            np.array([0.5]), "radian", "direction.synthetic.triplet"
        )
        np.testing.assert_allclose(
            score.degrees("synthetic", {"triplet": radians}, "triplet"),
            [np.degrees(0.5)],
        )
        wrong = study.data.quantity(
            np.array([0.5]), "dimensionless", "direction.synthetic.triplet"
        )
        with pytest.raises(ValueError, match="explicit angle unit"):
            score.degrees("synthetic", {"triplet": wrong}, "triplet")


def test_offline_bibliography_is_detached_and_specific_to_geometry():
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("read directions") as cap:
        data = score.read()
        report = score.bibliography(data)
    assert cap.attribution.to_dict()["uses"] == []
    assert report.strip() == study.BASE.with_suffix(".bib").read_text().strip()
    assert "10.13018/BMR" not in report
    for ref, _, _ in study.credits():
        assert ref["doi"] in report
    use = next(
        u
        for u in data["attribution"]["uses"]
        if u["item_id"] == "doi:10.1107/S0567739478001680"
    )
    use["roles"] = ["scientific_background"]
    with pytest.raises(ValueError, match="direction source"):
        score.verify_credits(data)
