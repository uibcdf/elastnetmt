"""Numerical, provenance and replay controls for the four 3PGF conditions."""

import json

import numpy as np
import pytest

from devtools import antibody_resolution as study

RECORD = study.GEOMETRY.with_name("2026-12-27-3pgf-antibody.json")


@pytest.fixture
def saved():
    return json.loads(RECORD.read_text())


def test_partial_elimination_preserves_cross_weight_solve():
    # Each of three coordinates has two cross and two internal springs
    # in series. At scale 2 the three effective stiffnesses add to 1.
    incidence = np.zeros((4, 5))
    for k, (i, j) in enumerate(((0, 2), (2, 3), (3, 4), (4, 1))):
        incidence[k, [i, j]] = [1, -1]
    full = np.kron(incidence.T @ incidence, np.eye(3))
    reduced = study.condense(full, 2, [True, False, True])
    assert reduced.shape == (12, 12)
    for matrix in (full, reduced):
        assert study.interface_scale(matrix, 2, 1.0) == pytest.approx(2)
    with pytest.raises(ValueError, match="outside"):
        study.interface_scale(reduced, 2, 1.5)


def test_nonlinear_response_cycle_with_additive_stiffness():
    # The two partners add one and two to a unit scalar stiffness.
    states = {
        name: dict(domains=1 / k) for k, name in enumerate(study.mb.CONDITIONS, 1)
    }
    actual = study.effects(states, states, "domains")
    assert actual["D0"] == pytest.approx(-2 / 3)
    assert actual["D1"] == pytest.approx(-1 / 4)
    assert actual["cycle"] == pytest.approx(5 / 12)
    assert actual["with_percent"] == pytest.approx(-50)
    assert actual["without_percent"] == pytest.approx(-200 / 3)


def test_offline_with_other_length_units(saved, monkeypatch):
    def no_input(*args, **kwargs):
        pytest.fail("recomputed a molecular model")

    monkeypatch.setattr(study.mb, "prepare", no_input)
    monkeypatch.setattr(study.msm, "convert", no_input)
    monkeypatch.setattr(study.fp, "network", no_input)
    with study.puw.context(standard_units=["pm", "ps", "kJ/mol"]):
        study.verify(json.loads(json.dumps(saved, sort_keys=True)))


def test_all_four_conditions_and_distant_positions(saved):
    mapping = saved["mapping"]
    _, sites, _ = study.prior()
    avoid = set(sites["antibody"] + sites["maltose"] + mapping["network_neighbours"])
    for d, r in zip(
        mapping["anchors"]["domains"], mapping["anchors"]["remote"], strict=True
    ):
        assert r == sorted(set(d) - avoid)
    for law in study.RADII:
        a = study.summarize(saved, law)
        b = study.summarize(saved, law, "remote")
        assert a["delete"]["cycle"] == 0
        assert a["delete"]["with_gap_points"] == abs(a[study.REF]["with_percent"])
        assert a[study.REF]["cycle"] < 0 < b[study.REF]["cycle"]
        assert a["binary.relaxed"]["cycle"] < 0 < a["ca.relaxed"]["cycle"]
        assert (
            a["binary.relaxed"]["with_gap_points"] < a["ca.relaxed"]["with_gap_points"]
        )
    assert a[study.REF]["with_percent"] == pytest.approx(-0.73850, abs=1e-5)
    primary = study.summarize(saved)
    assert primary["binary.relaxed"]["with_gap_points"] == pytest.approx(
        0.06957, abs=1e-5
    )


def test_pair_mean_rms_and_single_position_omissions(saved):
    for law in study.RADII:
        scores = study.summarize(saved, law, "interface")
        for prefix in ("with", "without"):
            ranges = [
                scores[name + ".relaxed"][prefix + "_omissions"]["pair_rms_percent"]
                for name in study.ARMS
            ]
            assert ranges[0][1] < ranges[1][0] < ranges[1][1] < ranges[2][0]
    expr = study.summarize(saved, "anm12", "interface")
    assert (
        expr["ca.relaxed"]["with_gap_points"]
        < expr["binary.relaxed"]["with_gap_points"]
    )
    assert (
        expr["ca.relaxed"]["with_pair_rms_percent"]
        > expr["binary.relaxed"]["with_pair_rms_percent"]
    )
    assert expr["binary.relaxed"]["with_pair_rms_percent"] == pytest.approx(
        7.50882, abs=1e-5
    )


def test_transfer_is_fixed_by_the_two_donor_copies(saved):
    cell = saved["results"]["anm12"]
    assert cell["rows"]["binary.transferred"]["weight"] == pytest.approx(
        (4.194964259 + 4.138987947) / 2
    )
    row = cell["rows"]["footprint.transferred"]
    row["weight"] *= 2
    row["nominal"] *= 2
    row["relaxed"] *= 2
    with pytest.raises(ValueError, match="transferred weight"):
        study.verify(saved)


@pytest.mark.parametrize("key", ["operator_error", "pair_error"])
def test_reject_additivity_failures(saved, key):
    saved["results"]["anm12"]["rows"]["binary.nominal"]["null"][key] = 1e-5
    with pytest.raises(ValueError, match="Additive"):
        study.verify(saved)


@pytest.mark.parametrize("key", ["nominal", "weight", "relaxed"])
def test_reject_invalid_stiffness(saved, key):
    saved["results"]["anm14"]["rows"]["ca.relaxed"][key] = float("nan")
    with pytest.raises(ValueError):
        study.verify(saved)


def test_distinguish_unattainable_and_missing(saved):
    rows = saved["results"]["anm12"]["rows"]
    rows["ca.relaxed"] = {"unavailable": "outside the tested cross-weight range"}
    study.verify(saved)
    assert study.summarize(saved, field="interface")["ca.relaxed"] == rows["ca.relaxed"]
    del rows["ca.relaxed"]
    with pytest.raises(ValueError, match="Incomplete"):
        study.verify(saved)


def test_reject_lost_light_chain_or_overlapping_load(saved):
    mapping = saved["mapping"]
    saved_contacts = mapping["contacts"]
    mapping["contacts"] = [
        item for item in saved_contacts if item[1] in mapping["nodes"]["F"][:222]
    ]
    with pytest.raises(ValueError, match="contacts"):
        study.verify(saved)
    mapping["contacts"] = saved_contacts
    mapping["anchors"]["remote"][1].append(330)
    with pytest.raises(ValueError, match="load positions"):
        study.verify(saved)


def test_reject_modified_pairs_and_force_balance(saved):
    state = saved["results"]["anm12"]["rows"]["footprint.relaxed"]["RSF"]
    state["pairs"][0] += 0.1
    with pytest.raises(ValueError, match="local mean"):
        study.verify(saved)
    state["pairs"][0] -= 0.1
    state["intact"]["remote"] = 1
    with pytest.raises(ValueError, match="intact response"):
        study.verify(saved)


def test_reject_inconsistent_sugar_and_shared_support(saved):
    cell = saved["results"]["anm14"]
    cell["fragment_sugar_edges"] = 1
    with pytest.raises(ValueError, match="cross edges"):
        study.verify(saved)
    cell["fragment_sugar_edges"] = 0
    cell["supports"]["common_edges"].pop()
    with pytest.raises(ValueError, match="common edges"):
        study.verify(saved)


def test_ackredit_detached_export_and_roles(saved):
    provider = pytest.importorskip("ackredit")
    with provider.capture("reader") as reader:
        bib = study.ir.bibliography(saved)
        assert bib.strip() == RECORD.with_suffix(".bib").read_text().strip()
    assert reader.attribution.to_dict()["uses"] == []
    with provider.capture("nested") as outer:
        for _ in range(2):
            with provider.capture("3PGF study") as inner:
                study.credit_sources()
            assert len(inner.attribution.to_dict()["items"]) == 4
    assert len(outer.attribution.to_dict()["items"]) == 4
    uses = saved["attribution"]["uses"]
    actual = next(u for u in uses if u["item_id"] == "doi:10.1186/1472-6807-10-26")
    actual["context"]["implementation"] = "reproduction"
    with pytest.raises(ValueError, match="credit"):
        study.verify(saved)


def test_single_occupancy_match_can_miss_cycle(saved):
    scores = study.summarize(saved)
    ca = scores["ca.transferred"]
    assert ca["with_gap_points"] < 0.009
    assert ca["cycle"] > 0 > scores[study.REF]["cycle"]
    assert scores["binary.transferred"]["cycle"] < 0


def test_control_sites_change_domain_motion_and_local_distances_differently(saved):
    for law in study.RADII:
        for field, expected in (("domains", 6), ("interface", 0)):
            results = study.summarize(saved, law, field)
            larger = sum(
                results[patch + ".relaxed"]["D1"] < results[study.REF]["D1"]
                for patch in study.CONTROLS
            )
            assert larger == expected


def test_reject_changed_radius_with_valid_unit(saved):
    saved["radii"]["contact"] = study.QuantityRecord.from_quantity(
        study.puw.quantity(5, "angstrom"), field="antibody.contact", unit="angstrom"
    ).to_dict()
    with pytest.raises(ValueError, match="radius"):
        study.verify(saved)
