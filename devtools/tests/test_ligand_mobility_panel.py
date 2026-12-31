"""Replay the ligand panel arithmetic without fetching structures."""

import gzip
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from devtools import ligand_mobility_panel as panel

ROOT = Path(__file__).parents[2] / "devguide" / "validation"


def _read(name):
    stem = f"2026-12-31-{name}"
    receipt = json.loads((ROOT / f"{stem}.json").read_text())
    data = gzip.decompress((ROOT / f"{stem}-profiles.json.gz").read_bytes())
    assert sha256(data).hexdigest() == receipt["uncompressed_profile_sha256"]
    profiles = json.loads(data)
    cases = receipt["cases"]
    assert len(profiles) == receipt["measured"]
    assert set(profiles) == {k for k, c in cases.items() if c["status"] == "measured"}
    assert receipt["cutoff_angstrom"] == panel.CUTOFF
    assert receipt["n_modes"] == "all" and not receipt["pbc"]
    assert receipt["spring"] == 1 and receipt["tolerance"] == panel.ATOL
    uses = receipt["attribution"]["uses"]
    assert any(
        item["item_id"] == "doi:10.3389/fmolb.2021.733148"
        and "scientific_background" in item["roles"]
        and item["context"]["implementation"] == "adaptation"
        for item in uses
    )
    for code, case in cases.items():
        assert (case["ligands"], case["sha256"]) == panel.PANEL[code]
        if case["status"] != "measured":
            continue
        row = profiles[code]
        receptor = set(row["receptor_atoms"])
        n = case["receptor_nodes"]
        assert len(receptor) == len(row["receptor_atoms"]) == n
        assert len(set(row["group_indices"])) == n
        assert len(row["chain_id"]) == len(row["group_id"]) == n
        assert receptor.isdisjoint(row["partner_atoms"])
        assert len(set(row["partner_atoms"])) == case["ligand_nodes"]
        assert case["components_without"] == case["components_with"] == 1
        assert case["maximum_control_error"] <= panel.ATOL
        assert case["centered"]["increased"] == 0
        for key, result in panel._summarize(row).items():
            assert result == pytest.approx(case[key], abs=1e-15, rel=0)
            assert sum(result[s] for s in ("increased", "decreased", "neutral")) == n
        # With no background in the deletion, both origins are identical.
        np.testing.assert_allclose(
            row["without_partner"],
            row["centered_without_partner"],
            rtol=0,
            atol=panel.ATOL,
        )
    return cases


def test_first_pass_keeps_the_entire_panel_and_the_original_size_budget():
    cases = _read("ligand-panel")
    assert set(cases) == set(panel.PANEL)
    assert set(panel.DEFERRED) == {
        k for k, v in cases.items() if v["status"] == "size_limit"
    }
    for code, case in cases.items():
        assert (case["receptor_nodes"] + case["ligand_nodes"] > panel.LIMIT) == (
            code in panel.DEFERRED
        )
    assert {
        code for code, case in cases.items() if case.get("raw", {}).get("increased")
    } == {"4JAF", "1W96", "3H30"}


def test_two_deferred_inputs_complete_the_panel_without_changing_selections():
    first = _read("ligand-panel")
    later = _read("ligand-panel-deferred")
    assert set(later) == set(panel.DEFERRED)
    for code, row in later.items():
        assert first[code]["status"] == "size_limit"
        assert row["status"] == "measured"
        for key in (
            "receptor_nodes",
            "ligand_nodes",
            "alternate_A_atoms",
            "other_alternate_atoms",
            "copies",
            "sha256",
        ):
            assert first[code][key] == row[key]
    completed = {**first, **later}
    assert len(completed) == 9
    assert all(row["status"] == "measured" for row in completed.values())
    for observable, count in (
        ("raw", 5),
        ("centered", 0),
        ("fraction_of_receptor_trace", 9),
    ):
        assert (
            sum(row[observable]["increased"] > 0 for row in completed.values()) == count
        )


def test_raw_increase_and_trace_redistribution_can_disagree():
    data = dict(
        without_partner=[1.0, 1.0],
        with_partner=[0.5, 0.9],
        centered_without_partner=[1.0, 1.0],
        centered_with_partner=[0.5, 0.5],
    )
    result = panel._summarize(data)
    assert result["raw"]["increased"] == 0
    assert result["fraction_of_receptor_trace"]["increased"] == 1
    with pytest.raises(ValueError, match="passive"):
        panel._summarize(dict(data, centered_with_partner=[1.5, 1.5]))


def test_origin_variance_and_cross_term_reproduce_all_positives():
    from devtools import ligand_origin_terms

    record = ligand_origin_terms.run()
    stored = json.loads((ROOT / "2026-12-31-ligand-origin-terms.json").read_text())
    assert record["inputs"] == stored["inputs"]
    assert (
        record["totals"]
        == stored["totals"]
        == dict(
            receptor_nodes=11354,
            raw_positive=1954,
            internal_positive=0,
            positive_without_cross_term=107,
            positive_only_with_cross_term=1852,
            positive_only_without_cross_term=5,
        )
    )
    for code, row in record["cases"].items():
        archived = stored["cases"][code]
        for k in (
            "translation_variance_delta",
            "minimum_cross_delta",
            "maximum_cross_delta",
        ):
            assert row[k] == pytest.approx(archived[k], abs=1e-14)
        assert row["counts"] == archived["counts"]
        n = row["counts"]
        assert (
            n["raw_positive"]
            == n["positive_without_cross_term"]
            + n["positive_only_with_cross_term"]
            - n["positive_only_without_cross_term"]
        )
