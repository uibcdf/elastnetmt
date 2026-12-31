"""Offline checks against the independent PDZ3 measurement and coverage records."""

import json
from hashlib import sha256

import pytest

from devtools import pdz3_cycle_robustness as study

BASE = study.resolution.PRIOR
RECORD = BASE.with_name("2026-12-29-pdz3-cycle-robustness.json")
DATA = json.loads(RECORD.read_text())


@pytest.mark.parametrize("panel", ["observed", "shared", "prepared"])
@pytest.mark.parametrize("weighting", ["count", "binary"])
@pytest.mark.parametrize("prefix,cutoff", [("heavy", 4.5), ("wide", 5)])
def test_signed_cycles_across_settings_match_the_original_record(
    panel, weighting, prefix, cutoff
):
    original = json.loads(BASE.read_text())
    assert DATA["baseline_sha256"] == sha256(BASE.read_bytes()).hexdigest()
    assert DATA["pair"] == [330, 372]
    assert DATA["codes"] == study.CODES
    assert DATA["max_abs_error"] < DATA["absolute_tolerance"] == 1e-8
    assert DATA["reference_configuration"] == "shared_heavy_count"
    assert len(DATA["cases"]) == 12
    law = f"{prefix}_{weighting}"
    row = DATA["cases"][f"{panel}_{law}"]
    assert row["weighting"] == weighting
    assert row["cutoff_angstrom"] == cutoff
    assert row["panel"] == panel
    records = (
        original["common_backbone"]["results"]
        if panel == "prepared"
        else original["results"][panel]
    )
    for role in ("B", "C"):
        reference, first, second, double = [
            records[code][law][role] for code in ("5HED", "5HF1", "5HFC", "5HFF")
        ]
        assert row[role] == pytest.approx(double - first - second + reference, abs=1e-8)
        spring, operator = row["predictions"][role]
        assert (
            spring
            == {
                "observed": "incomplete_map",
                "shared": "negative_spring",
                "prepared": "available",
            }[panel]
        )
        if operator == "available":
            assert abs(row["operator_minimum_eigenvalue"][role]) < 1e-8
        else:
            assert operator == "invalid_spectrum" and weighting == "binary"
            assert row["operator_minimum_eigenvalue"][role] < -0.25
    assert row["effect_cycle"] == pytest.approx(row["C"] - row["B"], abs=1e-12)


@pytest.mark.parametrize(
    "weighting, counts", [("count", (6, 6, 2)), ("binary", (6, 2, 2))]
)
def test_reporter_support_is_the_intersection_of_both_contexts(weighting, counts):
    cases = [row for row in DATA["cases"].values() if row["weighting"] == weighting]
    sections = DATA["by_weighting"][weighting]["reporter"]
    for key, number in zip(("available", "stiffness", "complete"), counts, strict=True):
        columns = {"available": (), "stiffness": (1,), "complete": (0, 1)}[key]
        expected = [
            r["effect_cycle"]
            for r in cases
            if all(
                statuses[col] == "available"
                for statuses in r["predictions"].values()
                for col in columns
            )
        ]
        row = sections[key]
        assert row["observed"] == len(expected) == number
        assert row["minimum"] == min(expected)
        assert row["maximum"] == max(expected)
        assert row["positive"] == sum(x > 1e-8 for x in expected)
        assert row["negative"] == sum(x < -1e-8 for x in expected)
        assert row["zero"] == sum(abs(x) <= 1e-8 for x in expected)


def test_every_pair_has_one_sign_category_in_two_setting_comparisons():
    assert DATA["pair_count"] == 117 * 116 // 2
    groups = [
        DATA["count_vs_binary"],
        *(v["all_pairs"] for v in DATA["by_weighting"].values()),
    ]
    assert sum(map(len, groups)) == 20
    for group in groups:
        for comparison in group.values():
            first, second = [DATA["cases"][key] for key in comparison["labels"]]
            assert (
                sum(
                    first[k] != second[k]
                    for k in ("panel", "cutoff_angstrom", "weighting")
                )
                == 1
            )
            assert (
                sum(
                    comparison[key]
                    for key in (
                        "reversals",
                        "zero_and_nonzero",
                        "all_positive",
                        "all_negative",
                        "all_zero",
                    )
                )
                == comparison["supported"]
                == DATA["pair_count"]
            )
    counts = DATA["by_weighting"]["count"]["all_pairs"]
    assert counts["shared_cutoffs"]["reversals"] == 1190
    assert counts["shared_to_prepared_heavy"]["reversals"] == 2418
    assert DATA["count_vs_binary"]["shared_heavy"]["reversals"] == 1435


def test_wider_binary_contacts_hide_the_second_substitution():
    count = DATA["cases"]["prepared_wide_count"]["changed_edges"]
    binary = DATA["cases"]["prepared_wide_binary"]["changed_edges"]
    for change in ("reference_to_single_b", "single_a_to_double"):
        assert count[change] == 5
        assert binary[change] == 0
    case = DATA["count_vs_binary"]["prepared_wide"]
    assert case["reversals"] == 0
    assert case["zero_and_nonzero"] == 6433
    assert case["all_zero"] == 353
    assert DATA["cases"]["prepared_wide_binary"]["effect_cycle"] == 0


def test_attribution_is_attached_to_calculation_and_calibration():
    uses = DATA["attribution"]["uses"]
    assert not any(u["used_by"] == "summarize_mutation_cycle_robustness" for u in uses)
    assert {
        u["item_id"] for u in uses if u["used_by"] == "decompose_mutation_cycle"
    } == {"doi:10.1063/1.3013558", "doi:10.1016/S1359-0278(97)00024-2"}
    assert {u["item_id"] for u in uses if u["used_by"] == "PDZ3 T-2F calibration"} == {
        "doi:10.1002/prot.70188",
        "doi:10.1016/j.cell.2016.05.047",
    }


def test_replay_stops_on_wrong_input_hash(tmp_path):
    (tmp_path / "5HED.pdb").write_bytes(b"unexpected")
    with pytest.raises(ValueError, match="input hash changed"):
        study.run(tmp_path)
