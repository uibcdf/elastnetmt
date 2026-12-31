"""Offline checks of the two archived PDZ3 T-2F cycles and their original terms."""

import json
from hashlib import sha256

import numpy as np
import pytest

from devtools import pdz3_mutation_cycle as replay

RECORD = replay._BASELINE.with_name("2026-12-29-pdz3-mutation-cycle.json")


@pytest.mark.parametrize("shared", [False, True])
def test_replay_matches_every_observed_term_before_the_contrast(shared):
    baseline = json.loads(replay._BASELINE.read_text())
    data = json.loads(RECORD.read_text())
    assert data["baseline_sha256"] == sha256(replay._BASELINE.read_bytes()).hexdigest()
    assert data["codes"] == replay.CODES
    assert data["columns"] == ["B", "C", "D"]
    assert data["pair"] == [330, 372]
    assert data["cutoff_angstrom"] == baseline["cutoff_angstrom"]
    assert (
        data["exponential_decay_length_angstrom"]
        == baseline["exponential_decay_length_angstrom"]
    )
    assert data["absolute_tolerance"] == baseline["absolute_tolerance"] == 1e-8
    row = data["shared" if shared else "observed"]
    sources = baseline["t2f_common_nodes" if shared else "results"]
    expected = []
    for code in ("5HED", "5HF1", "5HFC", "5HFF"):
        b = sources[code]["R_330_372_without_peptide"]
        c = sources[code]["R_330_372"]
        expected.append([b, c, c - b])
    measured = np.asarray(row["values"])
    np.testing.assert_allclose(measured, expected, atol=1e-8, rtol=0)
    error = abs(measured[:, :2] - np.asarray(expected)[:, :2]).max()
    assert row["max_abs_error"] == error
    np.testing.assert_allclose(
        row["cycles"], np.array([1, -1, -1, 1]) @ expected, atol=1e-8, rtol=0
    )
    assert row["comparable_pairs"] == 117 * 116 // 2
    assert row["reference_sites"] == (117 if shared else 118)
    assert row["mapped_spring_cycles"] == 1761
    assert row["incomplete_spring_cycles"] == (0 if shared else 263)
    # All variant nodes have a reference counterpart. The converse
    # fails for some reference atoms on the observed panel.
    assert sum(row["unmapped_variant_contacts"].values()) == 0


def test_panel_credits_are_distinct_from_network_methods():
    credit = json.loads(RECORD.read_text())["attribution"]
    by_id = {use["item_id"]: use for use in credit["uses"]}
    assert {item["id"] for item in credit["items"]} == set(by_id)
    for doi in ("doi:10.1016/S1359-0278(97)00024-2", "doi:10.1063/1.4936132"):
        assert by_id[doi]["used_by"] == "compare_partner_mutation_cycle"
    assert by_id["doi:10.1002/prot.70188"]["context"]["implementation"] == "adaptation"
    assert by_id["doi:10.1016/j.cell.2016.05.047"]["context"]["pdb"] == list(
        replay.CODES.values()
    )
    assert "doi:10.1063/1.3013558" not in by_id


def test_reject_wrong_input_before_building_any_model(tmp_path):
    (tmp_path / "5HED.pdb").write_text("unverified")
    with pytest.raises(ValueError, match="hash changed for 5HED"):
        replay.run(tmp_path)
