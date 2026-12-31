"""Offline PDZ3 representation checks and independent small-network controls."""

import json

import numpy as np
import pytest
from pyunitwizard.record import QuantityRecord

from devtools import pdz3_resolution as study

RECORD = study.PRIOR.with_name("2026-12-27-pdz3-resolution.json")


@pytest.fixture
def saved():
    return json.loads(RECORD.read_text())


def test_scalar_match_and_grounded_load():
    # A unit receptor spring and a parallel chain with two cross springs
    # of weight k and one internal spring of weight 1.
    laplacian = np.array(
        [[2, -1, -1, 0], [-1, 2, 0, -1], [-1, 0, 2, -1], [0, -1, -1, 2]], dtype=float
    )
    for k in (0.3, 1, 10):
        target = k / (2 + k)
        assert study.interface_scale(
            laplacian, 2, target, components=1
        ) == pytest.approx(k, abs=1e-8)
    assert study.balanced_response(laplacian, (0, 1)) == pytest.approx(0.75)
    with pytest.raises(ValueError, match="outside"):
        study.interface_scale(laplacian, 2, 1.1, components=1)
    with pytest.raises(ValueError, match="scalar"):
        study.interface_scale(laplacian, 2, 1.1, components=2)


def test_offline_with_nondefault_units(saved, monkeypatch):
    monkeypatch.setattr(
        study.contacts, "_load", lambda *_: pytest.fail("reading coordinates")
    )
    monkeypatch.setattr(study, "network", lambda *_: pytest.fail("solving networks"))
    with study.puw.context(standard_units=["pm", "ps", "kJ/mol"]):
        study.verify(json.loads(json.dumps(saved, sort_keys=True)))
    for entry in saved["results"]["shared"].values():
        peptide = entry["mapping"]["peptide"]
        assert set(peptide) == set("3456789")
        assert [len(v) for v in study.selections(peptide).values()] == [58, 28, 7]


def test_wrong_but_valid_cutoff(saved):
    saved["design"]["radii"]["site"] = QuantityRecord.from_quantity(
        study.puw.quantity(5, "angstrom"), field="pdz3.site", unit="angstrom"
    ).to_dict()
    with pytest.raises(ValueError, match="cutoff"):
        study.verify(saved)


@pytest.mark.parametrize(
    "key", ["nominal", "relaxed", "D", "balanced", "projection_error", "max_increase"]
)
def test_reject_inconsistent_mechanical_data(saved, key):
    opt = saved["results"]["observed"]["5HFC"]["laws"]["heavy_count"]["options"]
    opt["alpha"]["rows"]["relaxed"][key] += 1e-4
    with pytest.raises(ValueError):
        study.verify(saved)


def test_withhold_partial_cycle_and_failed_stiffness_control(saved):
    saved["prepared_max_abs_stiffness_cycle"]["heavy_count"]["alpha.unit"] = 0.1
    with pytest.raises(ValueError, match="stiffness cycle"):
        study.verify(saved)
    del saved["results"]["observed"]["5HFF"]
    with pytest.raises(ValueError, match="Incomplete mutation cycle"):
        study.verify(saved)


def test_incomplete_backbone_and_changed_site(saved):
    model = saved["results"]["prepared"]["5HED"]["mapping"]
    model["site"].pop()
    with pytest.raises(ValueError, match="prepared site"):
        study.verify(saved)
    del model["peptide"]["7"]["O"]
    with pytest.raises(ValueError, match="Incomplete peptide"):
        study.selections(model["peptide"])


def test_reuse_references_and_render_without_new_credit(saved):
    ackredit = pytest.importorskip("ackredit")
    keys = {f"doi:{doi}" for doi, *_ in study.ARTICLES}
    with ackredit.capture("comparison") as parent:
        for _ in range(2):
            with ackredit.capture("panel") as nested:
                study.credit_panel()
            assert {i["id"] for i in nested.attribution.to_dict()["items"]} == keys
    assert {i["id"] for i in parent.attribution.to_dict()["items"]} == keys
    with ackredit.capture("read only") as reader:
        study.verify(saved)
        bib = study.bibliography(saved)
        assert bib.strip() == RECORD.with_suffix(".bib").read_text().strip()
        assert all(bib.count("doi = {" + doi + "}") == 1 for doi, *_ in study.ARTICLES)
    assert not reader.attribution.to_dict()["uses"]


def test_reject_misattribution(saved):
    uses = saved["attribution"]["uses"]
    u = next(u for u in uses if u["item_id"] == "doi:10.1371/journal.pcbi.1004678")
    u["context"]["implementation"] = "reproduction"
    with pytest.raises(ValueError, match="attribution"):
        study.verify(saved)


def test_cycle_is_not_a_substitute_for_individual_variant_errors(saved):
    summary = study.summarize(saved)
    assert summary["variant_order"] == ["5HED", "5HF1", "5HFC", "5HFF"]
    primary = summary["options"]
    assert primary["heavy.unit"]["cycle_D"] == pytest.approx(-0.04944931)
    assert primary["backbone.relaxed"]["cycle_error"] == pytest.approx(
        0.001625, abs=1e-6
    )
    assert (
        primary["alpha.relaxed"]["max_variant_error"]
        < primary["backbone.relaxed"]["max_variant_error"]
    )
    for row in primary.values():
        assert row["cycle_C"] - summary["cycle_B"] == pytest.approx(row["cycle_D"])
    for panel in ("shared", "observed"):
        for law in study.LAWS:
            rows = study.summarize(saved, panel, law)["options"]
            assert (
                min(
                    (rows[f"{name}.relaxed"]["cycle_error"], name)
                    for name in (*study.MOBILE[1:], *study.PATCHES)
                )[1]
                == "backbone"
            )
    null = study.summarize(saved, "prepared", "ca")["options"]
    assert null["deletion"]["cycle_error"] == 0
    assert null["deletion"]["max_variant_error"] > 0.12


def test_normalization_changes_additivity_even_on_a_fixed_site(saved):
    study.verify(saved)
    residuals = saved["prepared_max_abs_stiffness_cycle"]["heavy_count"]
    assert residuals["B"] == residuals["footprint.unit"] == 0
    assert residuals["footprint.relaxed"] == pytest.approx(0.084860778)
    assert residuals["footprint.nominal"] == pytest.approx(0.188461538)
    assert residuals["all_pairs.relaxed"] < study.ATOL
    residuals["footprint.nominal"] = 0
    with pytest.raises(ValueError, match="stiffness cycle"):
        study.verify(saved)


def test_fixed_support_controls_remain_separate(saved):
    primary = study.summarize(saved)
    sites = primary["fixed_site_cycles_D"]
    assert sites["footprint.intersection"] == pytest.approx(0.005097976)
    assert sites["footprint.union"] == pytest.approx(-0.029756370)
    controls = study.summarize(saved, "prepared", "heavy_count")
    assert controls["fixed_edge_cycles_D"]["relaxed"] == pytest.approx(0.001503931)
    assert controls["options"]["footprint.relaxed"]["cycle_D"] == pytest.approx(
        0.001290, abs=1e-6
    )
    saved["support_controls"]["5HED"]["prepared_edges"].pop()
    with pytest.raises(ValueError, match="prepared edges"):
        study.verify(saved)
