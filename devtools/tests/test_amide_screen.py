"""NH-R8. Synthetic triplets, review accounting and an independent event count."""

import csv
import json
from copy import deepcopy

import numpy as np
import pytest
from pyunitwizard.record import RecordError

from devtools import amide_direction as direction
from devtools import amide_direction_score as earlier
from devtools import amide_free as free
from devtools import amide_modal_score as prior
from devtools import amide_orientation as axes
from devtools import amide_screen as screen
from devtools import amide_screen_check as check
from devtools import amide_screen_score as score
from devtools import amide_screen_study as study


@pytest.fixture(scope="module")
def pred():
    return score.read()


@pytest.fixture(scope="module")
def results(pred):
    return score.summarize(pred)


def test_turn_expansion_and_changed_unit_policy(pred):
    saved = earlier.degrees("screen.synthetic", pred["controls"], "gap")
    with screen.puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        values = screen.controls()
        np.testing.assert_allclose(saved, values, atol=1e-7, rtol=0)
        assert values[1] > screen.THRESHOLD
        assert values[2] < 1e-8
        record = pred["panel"]["2LZJ"]
        rms = prior.angstrom("screen.2LZJ", record, "rms")
        np.testing.assert_allclose(rms[:, 0, :, -1, :], 1.0)
        with pytest.raises(RecordError):
            prior.angstrom("screen.2LZJ", dict(record, rms=record["peak"]), "rms")


def test_common_axes_translation_and_multiple_sites():
    rng = np.random.default_rng(72)
    xyz = rng.normal(size=(6, 7, 3))
    triads = [[1, 4, 5], [3, 2, 0], [0, 4, 6]]
    turn = np.array([[0.0, 0, 1], [1, 0, 0], [0, 1, 0]])
    baseline = screen.local(axes.structures(xyz), triads)
    changed = screen.local(
        axes.structures(xyz @ turn + rng.normal(size=(6, 1, 3))), triads
    )
    for k in baseline:
        np.testing.assert_allclose(changed[k], baseline[k], rtol=0, atol=1e-9)
    assert np.all(baseline["strain"] <= baseline["vector"] + 1e-12)


def test_fractional_cutoff_is_invariant_to_input_order():
    # One sure review and 0.55 expected reviews shared among four ties.
    scores = np.r_[2.0, 1.0 + 1e-10, np.ones(3), np.zeros(26)]
    flags = screen.flags(scores)
    check.check_order(scores, flags)
    weights = screen.probabilities(flags)
    np.testing.assert_allclose(weights, np.r_[1, np.full(4, 0.55 / 4), np.zeros(26)])
    np.testing.assert_allclose(
        screen.probabilities(screen.flags(scores[::-1])), weights[::-1]
    )
    np.testing.assert_allclose(
        screen.probabilities(screen.flags(np.ones((8, 5)))), 0.05
    )
    for bad in ([], [1, np.nan], [-1, 2]):
        with pytest.raises(ValueError):
            screen.flags(bad)
    for bad in ([0, 2, 2], [0, 0], [1, 3, 0]):
        with pytest.raises(ValueError):
            screen.probabilities(bad)


def test_fractional_misses_and_undefined_rates():
    weights = np.array([[1.0, 0.25, 0.25, 0.0]])
    positions = np.arange(10, 14)
    event = np.array([[True, True, False, False]])
    r = score.metrics(event, weights, positions)
    assert r["misses"] == 0.75
    assert r["possible_missed_positions"] == "11"
    assert r["cost_per_1000"] == 1000 * (1.5 + 20 * 0.75) / 4
    assert r["false_positive_rate"] == 0.125
    assert score.metrics(event & False, weights, positions)["recall"] is None
    assert (
        score.metrics(event | True, weights, positions)["false_positive_rate"] is None
    )
    with pytest.raises(ValueError, match="Empty"):
        score.metrics(event[:0], weights[:0], positions)


def test_corruption_and_swapped_structure_indices_fail_before_scoring(tmp_path, pred):
    corrupt = tmp_path / "predictions.json.gz"
    corrupt.write_bytes(study.PRED.read_bytes()[:-1])
    with pytest.raises(ValueError, match="Changed frozen input"):
        score.read(corrupt)
    code = "2JUO"
    case = pred["panel"][code]
    old = prior.read()["panel"][code]
    with pytest.raises(ValueError, match="panel axes"):
        score.align(
            code,
            dict(case, structure_indices=case["structure_indices"][::-1]),
            old,
            direction.mappings()[code],
        )


def test_independent_counts_from_all_signed_records(pred):
    raw = prior.read()["panel"]
    seen = 0
    counts = {}
    for code, p in pred["panel"].items():
        for i, r in enumerate(raw[code]["structures"]):
            gaps = earlier.degrees(f"modal.{code}.{i}", r, "gap")
            seen += gaps.size
            for j in range(2):
                events = gaps[:, j] >= 5
                totals = counts.setdefault((code in free.PRIMARY, j), np.zeros(4))
                totals[0] += events.sum()
                for col, k in enumerate(("strain", "node", "vector"), 1):
                    d = np.asarray(p["flags"][k][i][j])
                    # No actual event in these three rules lies on a fractional tie.
                    if np.any(d[events] == 1):
                        assert np.count_nonzero(d) > 0
                        assert np.count_nonzero(d) == pytest.approx(d.size * 0.05)
                    totals[col] += np.count_nonzero(d[events] == 0)
    assert seen == 633000
    np.testing.assert_array_equal(counts[True, 0], [1405, 2, 180, 0])
    np.testing.assert_array_equal(counts[True, 1], [486, 0, 55, 0])
    np.testing.assert_array_equal(counts[False, 0], [616, 4, 78, 0])


def test_offline_report_strata_and_primary_means(results):
    rows, summary = results
    assert len(rows) == 1008
    assert summary == json.loads(study.BASE.with_suffix(".json").read_text())
    with study.BASE.with_suffix(".csv").open(newline="") as source:
        assert list(csv.DictReader(source)) == [
            {k: str(v) if v is not None else "" for k, v in r.items()} for r in rows
        ]
    primary = summary["fixed_rms"]
    assert primary["strain_minus_node"] == pytest.approx(0.124313, abs=1e-6)
    assert primary["omit"]["2JUO"] == pytest.approx(0.102259, abs=1e-6)
    assert summary["modal_load"]["strain_minus_node"] < 0.10
    by_key = {
        (
            r["code"],
            r["structure_index"],
            r["design"],
            r["rule"],
            r["sign"],
            r["region"],
        ): r
        for r in rows
    }
    for key, r in by_key.items():
        code, i, design, rule, side, region = key
        if side != "both" or region != "all":
            continue
        assert r["inspection_fraction"] == pytest.approx(0.05)
        parts = [
            by_key[code, i, design, rule, s, a]
            for s in (-1, 1)
            for a in ("terminal", "internal")
        ]
        for name in ("opportunities", "events", "inspections", "misses"):
            assert sum(p[name] for p in parts) == pytest.approx(r[name])
    assert by_key["2LZJ", 8, "modal_load", "strain", "both", "all"]["recall"] is None
    assert by_key["2LZJ", 15, "fixed_rms", "strain", "both", "all"]["events"] == 24
    for sign, position in [(-1, "69"), (1, "68")]:
        assert (
            by_key["2JUO", "all", "fixed_rms", "strain", sign, "internal"][
                "possible_missed_positions"
            ]
            == position
        )


def test_ackredit_detached_sources_and_changed_method_role(pred):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("offline NH-R8") as cap:
        bib = score.bibliography(pred)
    assert not cap.attribution.to_dict()["uses"]
    assert bib.strip() == study.BASE.with_suffix(".bib").read_text().strip()
    assert "10.1016/S0006-3495(01)76033-X" in bib and "10.13018/BMR" not in bib
    attr = deepcopy(pred["attribution"])
    for use in attr["uses"]:
        if use["used_by"] == "sample_modes":
            use["roles"] = ["scientific_background"]
    with pytest.raises(ValueError, match="attribution"):
        score.verify_credits(dict(pred, attribution=attr))
