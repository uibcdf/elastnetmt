"""Offline receipts plus a live, optional DFND check on the prescribed tree."""

import json
from pathlib import Path

import numpy as np
import pytest

from devtools import branching_pocket as chamber
from devtools import pdz3_contact_comparison as panel

_RECORDS = Path(__file__).resolve().parents[2] / "devguide/validation"


def _read(name):
    return json.loads((_RECORDS / f"2026-12-26-{name}.json").read_text())


def test_reopen_chamber_without_detector(monkeypatch):
    monkeypatch.setattr(chamber, "_detect", lambda *_: pytest.fail("new detection"))
    saved = _read("branching-pocket")
    checks = chamber.verify(saved)
    for summary in checks:
        assert summary["counts"] == {"open": 2, "closed": 2, "unknown": 0}
    assert any(
        item["id"].startswith("topomt:software:")
        for item in saved["attribution"]["items"]
    )
    run = saved["runs"][0]
    assert run["threshold"]["decision"] == "unknown"
    assert run["failed"]["summary"]["open_fraction_bounds"] == [0.5, 0.75]
    assert run["failed"]["observations"][2]["reason"] == "injected detector failure"
    run["failed"]["summary"]["counts"]["open"] = 3
    with pytest.raises(ValueError, match="summary"):
        chamber.verify(saved)


@pytest.mark.parametrize("field", ["probe", "coordinates", "atom_radius"])
def test_reject_wrong_chamber_units(field):
    saved = _read("branching-pocket")
    obj = saved["runs"][0] if field == "probe" else saved
    obj[field]["unit"] = "nm"
    with pytest.raises(ValueError):
        chamber.verify(saved)


def test_ambiguous_matches_remain_unknown():
    comp = {
        "component_key": "A",
        "atom_indices": list(range(24)),
        "n_external_links": 0,
        "support_key": "whole",
        "flags": [],
    }
    parts = [
        dict(
            comp,
            component_key=str(i),
            atom_indices=list(range(i, i + 12)),
            support_key=f"part-{i}",
            n_external_links=1,
        )
        for i in (0, 12)
    ]
    assert chamber._observation(parts, chamber._WALL) == {
        "state": "unknown",
        "reason": "ambiguous",
    }
    assert chamber._observation([], chamber._WALL)["state"] == "unknown"
    assert (
        chamber._observation([dict(comp, flags=["marginal"])], chamber._WALL)["state"]
        == "unknown"
    )
    pytest.importorskip("topomt")
    parents, components = [-1, 0, 1], [[comp], parts, [comp]]
    matches = chamber._matches(parents, components)
    assert [len(edge) for edge in matches] == [2, 2]
    assert len(chamber._rank_openings(parents, components, matches)[0]) == 2
    summary = chamber._score(parents, components, matches)["summary"]
    assert summary["counts"] == {"open": 0, "closed": 1, "unknown": 1}
    assert [t["event"] for t in summary["transitions"]] == ["unknown", "unknown"]


def test_topomt_live_chamber_with_permuted_atoms_and_branches():
    pytest.importorskip("topomt")
    pytest.importorskip("ackredit")
    record = chamber.run()
    replay = chamber.verify(json.loads(json.dumps(record, allow_nan=False)))
    assert replay == chamber.verify(_read("branching-pocket"))


def test_pdz3_controls_are_recomputable_from_individual_cells():
    record = _read("pdz3-contacts")
    baseline = _read("pdz3-partners")
    assert record["baseline_max_error"] <= 1e-8
    for code, mapping in record["node_maps_receptor_then_peptide"].items():
        assert mapping["sha256"] == baseline["results"][code]["sha256"]
        assert [len(axis) for axis in mapping["shared"]] == [117, 58]
    for name, rows in record["results"].items():
        assert panel._cycles(rows) == record["double_minus_singles_plus_wt"][name]
        for laws in rows.values():
            assert len(laws) == 10
            for row in laws.values():
                assert row["change"] == pytest.approx(row["C"] - row["B"])
                assert row["change"] <= 1e-8
                assert row["reduction_error"] <= 1e-8
                assert row["edges"] == laws["ca"]["edges"] + row["gained"] - row["lost"]
            for family in ("heavy", "wide", "backbone"):
                binary, count, matched = [
                    laws[f"{family}_{label}"]
                    for label in ("binary", "count", "matched")
                ]
                assert binary["edges"] == count["edges"] == matched["edges"]
                assert matched["total_stiffness"] == pytest.approx(
                    binary["total_stiffness"]
                )
                assert matched["B"] * matched["scale"] == pytest.approx(count["B"])
    refs = {item["id"] for item in record["attribution"]["items"]}
    assert {
        "doi:10.1088/1478-3975/ac50ba",
        "doi:10.1002/prot.70188",
        "doi:10.1016/j.cell.2016.05.047",
    } <= refs


def test_common_backbone_does_not_hide_preparation_failures():
    record = _read("pdz3-contacts")
    fixed = record["common_backbone"]
    attempt = fixed["initial_5HED_double_attempt"]
    assert attempt["status"] == "incomplete"
    assert attempt["unassessed"][0]["group_name"] == "THR"
    assert fixed["template"] == "5HF1"
    assert fixed["results"]["5HF1"] == record["results"]["shared"]["5HF1"]
    for info in fixed["preparation"].values():
        assert not info["unassessed"]
        if info["generated"]:
            screen = info["steric_screen"]
            assert screen["length_unit"] == "nm"
            assert screen["n_pairs_unassessed"] == screen["n_overlaps"] == 0
    cycles = panel._cycles(fixed["results"])
    assert cycles == fixed["double_minus_singles_plus_wt"]
    for key in ("ca", "backbone_binary", "backbone_count", "backbone_matched"):
        np.testing.assert_allclose(list(cycles[key].values()), 0, atol=1e-8)
    residuals = fixed["maximum_absolute_stiffness_cycle"]
    assert max(residuals["heavy_count"].values()) < 1e-12
    assert residuals["wide_count"]["B"] == 1
    assert cycles["heavy_count"]["change"] > 0
    assert record["double_minus_singles_plus_wt"]["shared"]["heavy_count"]["change"] < 0


def test_missing_cycle_arm_and_different_inputs_are_detected(tmp_path):
    rows = _read("pdz3-contacts")["results"]["shared"]
    rows["5HFC"]["heavy_count"] = {"unresolved": "disconnected network"}
    assert panel._cycles(rows)["heavy_count"] is None
    (tmp_path / "5HED.pdb").write_bytes(b"wrong input")
    with pytest.raises(ValueError, match="input hash"):
        panel._load(tmp_path, _read("pdz3-partners"))


def test_coupling_keeps_the_internal_operator_on_interleaved_atoms():
    import molsysmt as msm

    import elastnetmt as enm

    xyz = enm.pyunitwizard.quantity(
        [[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [4.0, 0.0, 0.0]]], "angstrom"
    )
    system = msm.native.MolSys(n_atoms=3)
    system.structures = msm.native.Structures(coordinates=xyz)
    bare = enm.GaussianNetworkModel(
        system, selection="atom_index in [0,2]", spring=2.0, cutoff="all", pbc=False
    )
    bound, error, _ = panel._with_partner(system, bare, [1])
    assert error < 1e-10
    np.testing.assert_allclose(bound, [[0.0, 0.4], [0.4, 0.0]], atol=1e-10)
