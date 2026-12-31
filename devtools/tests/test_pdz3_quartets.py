"""Protect the alternative PDZ3 anchor conventions and mediator mapping."""

import json
from hashlib import sha256

import numpy as np
import pytest

from devtools import pdz3_quartets as scan


def test_published_readings_keep_their_anchor_and_common_support():
    baseline = json.loads(scan.BASELINE.read_text())
    record = json.loads(
        scan.BASELINE.with_name("2026-12-31-pdz3-quartets.json").read_text()
    )
    assert record["settings_sha256"] == sha256(scan.BASELINE.read_bytes()).hexdigest()
    assert record["triads_anchor_first"]["text"] == [330, 322, 372]
    assert record["triads_anchor_first"]["caption"] == [320, 330, 372]
    assert record["target"] == 332
    assert set(record["contrasts"]) == {f"{a}-{b}" for a, b in scan.TRANSITIONS}
    rows = record["results"]
    assert len(rows) == 7
    for code, row in rows.items():
        original = baseline["results"][code]
        assert row["sha256"] == original["sha256"]
        axis = dict(
            zip(row["receptor_group_ids"], row["receptor_atom_indices"], strict=True)
        )
        for name, triad in scan.TRIADS.items():
            reading = row["profiles"][name]
            assert reading["target_atom_indices"] == [
                axis[group] for group in (*triad, 332)
            ]
            assert reading["sites"] == sorted(set(range(300, 416)) - set(triad))
            values = np.array(reading["chi"])
            assert values.shape == (113,) and ((values >= 0) & (values <= 1)).all()
            assert reading["target"] == pytest.approx(
                values[reading["sites"].index(332)], abs=1e-11
            )
            assert reading["minor_abs_error"] < 1e-11
            if name == "caption":
                assert reading["target"] == pytest.approx(original["chi"], abs=1e-11)
    for a, b in scan.TRANSITIONS:
        for name in scan.TRIADS:
            result = scan.contrast(rows[a]["profiles"][name], rows[b]["profiles"][name])
            assert result == record["contrasts"][f"{a}-{b}"][name]
            assert result["shared"] == 113
            assert result["absolute_peak_site"] != 332
    pair = record["contrasts"]["5HEB-5HED"]
    assert pair["caption"]["target_delta"] == pytest.approx(-0.038322, abs=1e-6)
    assert pair["text"]["target_delta"] == pytest.approx(0.065326, abs=1e-6)


def test_signed_difference_joins_by_identity_and_retains_mediator_gaps():
    first = dict(sites=[332, 340, 342], chi=[0.7, 0.2, 0.5])
    second = dict(sites=[342, 339, 332], chi=[0.9, 0.1, 0.5])
    result = scan.contrast(first, second)
    assert result["target_delta"] == pytest.approx(-0.2)
    assert result["target_absolute_rank"] == 2
    assert result["absolute_peak_site"] == 342
    assert result["first_only"] == [340] and result["second_only"] == [339]
    with pytest.raises(ValueError, match="unique"):
        scan.contrast(first, dict(second, sites=[332, 339, 332]))


def test_public_scans_replay_all_mapped_control_values():
    source = scan.BASELINE.with_name("2026-12-31-pdz3-quartets.json")
    baseline = json.loads(source.read_text())
    record = json.loads(source.with_name("2026-12-31-pdz3-scan-check.json").read_text())
    assert record["baseline_sha256"] == sha256(source.read_bytes()).hexdigest()
    assert record["n_determinants"] == 7 * 4 * 113
    assert record["n_differences"] == 5 * 4 * 113
    assert (
        max(record["maximum_determinant_error"], record["maximum_delta_error"]) < 1e-11
    )
    for pair, readings in baseline["contrasts"].items():
        for name, value in readings.items():
            row = record["contrasts"][pair][name]
            assert row["target"]["delta"] == pytest.approx(
                value["target_delta"], abs=1e-11
            )
            assert row["target"]["absolute_rank"] == value["target_absolute_rank"]
            assert row["absolute_peak_site"] == value["absolute_peak_site"]


def test_direction_by_preparation_retains_partial_and_failed_edits():
    from devtools import pdz3_preparation_sensitivity as prep

    result = prep.run()
    assert result == json.loads(
        prep.SOURCE.with_name("2026-12-31-pdz3-preparations.json").read_text()
    )
    assert len(result["contrasts"]) == 48
    for context, opposite in (("B", 9), ("C", 4), ("C_minus_B", 9)):
        assert result["counts"][context] == dict(
            same=22 - opposite, opposite=opposite, unavailable=40, prepared_unresolved=2
        )
    assert result["rejected"]["5HFC"]["reference"]["overlaps"] == 14
    assert all(r["prepared"]["5HFC"] is None for r in result["contrasts"])
    values = json.loads(prep.SOURCE.read_text())
    row = values["5HED"]["4.5"]["partial"]["binary"]["C"]["372_on_reference"]
    row["states"].reverse()
    with pytest.raises(ValueError, match="reversed"):
        prep.compare(values)
