"""Offline checks of the two predictions against the original PDZ3 contrasts."""

import json
from hashlib import sha256

import pytest

from devtools import pdz3_cycle_stiffness as study

BASE = study.resolution.PRIOR
RECORD = BASE.with_name("2026-12-29-pdz3-cycle-stiffness.json")


@pytest.mark.parametrize("panel", ["observed", "shared", "prepared"])
@pytest.mark.parametrize("law", ["heavy_count", "wide_count"])
def test_measured_terms_and_independent_predictions(panel, law):
    ref = json.loads(BASE.read_text())
    report = json.loads(RECORD.read_text())
    assert report["baseline_sha256"] == sha256(BASE.read_bytes()).hexdigest()
    assert report["codes"] == study.CODES
    assert report["pair"] == [330, 372]
    assert report["prepared_template"] == "5HF1"
    assert report["peptide_cutoff_angstrom"] == 7.8
    assert report["atomic_cutoffs_angstrom"] == {"heavy_count": 4.5, "wide_count": 5.0}
    assert report["absolute_tolerance"] == 1e-8
    baseline = (
        ref["common_backbone"]["double_minus_singles_plus_wt"][law]
        if panel == "prepared"
        else ref["double_minus_singles_plus_wt"][panel][law]
    )
    data = report[panel][law]
    assert data["max_abs_error"] < 1e-8
    assert data["effect_cycle"] == pytest.approx(baseline["change"], abs=1e-8)
    for context in ("B", "C"):
        row = data[context]
        assert row["retained"] == 117
        assert row["observed_cycle"] == pytest.approx(baseline[context], abs=1e-8)
        assert row["balanced_load_max_error"] < 1e-8
        assert row["operator_status"] == "available"
        if panel == "observed":
            assert row["spring_status"] == "incomplete_map"
            assert row["incomplete_predictions"] > 0
        elif panel == "shared":
            assert row["spring_status"] == "negative_spring"
            assert row["incomplete_predictions"] == 0
            counts = {
                "heavy_count": {"B": 13, "C": 35},
                "wide_count": {"B": 9, "C": 31},
            }
            assert row["negative_predictions"] == counts[law][context]
            assert row["minimum_predicted_weight"] == (
                -9 if law == "heavy_count" else -17
            )
        else:
            assert row["spring_status"] == "available"
            assert row["minimum_predicted_weight"] >= 0
            expected = ref["common_backbone"]["maximum_absolute_stiffness_cycle"]
            assert row["operator_cycle_max"] == pytest.approx(
                expected[law][context], abs=1e-8
            )

    for row in (data, data["B"], data["C"]):
        observed = row["effect_cycle"] if row is data else row["observed_cycle"]
        stiffness = row["stiffness_contribution"]
        assert observed == pytest.approx(
            stiffness + row["inversion_contribution"], abs=1e-12
        )
        if panel == "prepared":
            assert stiffness == pytest.approx(
                row["raw_contribution"] + row["relaxation_contribution"], abs=1e-12
            )
            assert row["relaxation_contribution"] == pytest.approx(0, abs=1e-12)
        else:
            assert row["raw_contribution"] is row["relaxation_contribution"] is None
    for term in study.TERMS:
        if data[term] is not None:
            assert data[term] == pytest.approx(
                data["C"][term] - data["B"][term], abs=1e-12
            )
    if panel == "prepared":
        expected_raw = 0.0 if law == "heavy_count" else -0.000199076990895
        assert data["raw_contribution"] == pytest.approx(expected_raw, abs=1e-12)


def test_credits_distinguish_reduction_from_contacts_and_calibration():
    uses = json.loads(RECORD.read_text())["attribution"]["uses"]
    assert {
        u["item_id"] for u in uses if u["used_by"] == "decompose_mutation_cycle"
    } == {"doi:10.1016/S1359-0278(97)00024-2", "doi:10.1063/1.3013558"}
    assert {u["item_id"] for u in uses if u["used_by"] == "PDZ3 T-2F calibration"} == {
        "doi:10.1002/prot.70188",
        "doi:10.1016/j.cell.2016.05.047",
    }
    assert any(
        u["item_id"] == "doi:10.1088/1478-3975/ac50ba"
        and u["used_by"] == "get_force_constant_matrix"
        for u in uses
    )


def test_changed_input_stops_the_replay_before_reading_a_structure(tmp_path):
    (tmp_path / "5HED.pdb").write_bytes(b"different input")
    with pytest.raises(ValueError, match="hash changed for 5HED"):
        study.run(tmp_path)
