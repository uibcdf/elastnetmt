"""Test the receptor weight comparison and the intact-complex control."""

import json

import numpy as np
import pytest

from devtools import mbp_laws as study
from devtools import mbp_range as ranges


@pytest.fixture
def saved():
    path = study.contacts.PRIOR.with_name("2026-12-26-mbp-laws.json")
    return json.loads(path.read_text())


def test_intact_solution_agrees_with_reduction_and_rejects_a_free_motion():
    rng = np.random.default_rng(1725)
    xyz = rng.normal(size=(9, 3))
    i, j = np.triu_indices(len(xyz), 1)
    d = xyz[i] - xyz[j]
    d /= np.linalg.norm(d, axis=1)[:, None]
    incidence = np.eye(len(xyz))[i] - np.eye(len(xyz))[j]
    edges = (incidence[:, :, None] * d[:, None, :]).reshape(len(i), -1)
    h = (edges.T * rng.uniform(0.2, 2, len(i))) @ edges
    # Two unforced mobile sites follow the seven loaded receptor sites.
    k = 3 * 7
    loads = {
        "a": study.mb.load_vector(xyz[:7], (np.arange(3), np.arange(3, 7))).ravel(),
        "b": study.mb.load_vector(xyz[:7], ([1, 2], [4, 5])).ravel(),
    }
    reduced = h[:k, :k] - h[:k, k:] @ np.linalg.solve(h[k:, k:], h[k:, :k])
    projection = study.project(reduced, loads)
    assert projection["nullity"] == 6
    assert projection["variance"] == pytest.approx(
        study.constrained(h, xyz, loads), abs=1e-12
    )
    sparse = edges[(j < 8) | (i < 2)]
    failed = study.project(sparse.T @ sparse, loads)
    assert failed["nullity"] == 7 and failed["variance"] is None
    with pytest.raises(ValueError, match="rigid spectrum"):
        study.project(-h, loads)


def test_replay_uses_saved_stiffness_and_credits(saved, monkeypatch):
    monkeypatch.setattr(study, "prepare", lambda *_: pytest.fail("New inputs"))
    monkeypatch.setattr(study, "project", lambda *_: pytest.fail("New spectrum"))
    assert study.verify(saved) == {
        "observed": {"laws": 11, "unresolved_receptors": 0},
        "common": {"laws": 11, "unresolved_receptors": 6},
    }
    items = {v["id"] for v in saved["attribution"]["items"]}
    assert {
        "doi:10.1016/S0006-3495(01)76033-X",
        "doi:10.1063/1.3013558",
        "doi:10.1073/pnas.0902159106",
        "doi:10.1063/1.4936132",
        "doi:10.1088/1478-3975/ac50ba",
        "doi:10.1021/bi00159a003",
        "doi:10.1016/S0969-2126(97)00253-0",
        "doi:10.1038/nsmb.2002",
        "doi:10.1006/jmbi.2001.4695",
    } <= items
    assert any(i.startswith("software:molsysmt:") for i in items)


def test_restoration_depends_on_reporter(saved):
    observed = saved["panels"]["observed"]
    assert observed["matched_atoms"] == 2860
    results = observed["comparisons"]
    for row in results.values():
        domains = row["domains"]
        assert domains["shared"] > 0 and domains["other"] > 0
        assert domains["bridges"] < 0 and domains["matched_geometry"] < 0
        assert domains["maltose"] < 0
    assert {k for k, v in results.items() if v["wall"]["other"] < 0} == {
        "matched_count_4.5",
        "matched_binary_5",
        "matched_count_5",
    }
    assert results["inverse12"]["domains"]["maltose"] < -50
    assert results["inverse_all"]["domains"]["maltose"] > -3
    common = saved["panels"]["common"]
    assert common["matched_atoms"] == 2752
    for label in ("binary", "count"):
        row = common["laws"][f"matched_{label}_5"]["cases"]["1ANF"]
        assert row["receptor"]["nullity"] == 7 and row["low_degree"] == [175]
        comparison = common["comparisons"][f"matched_{label}_5"]["domains"]
        assert comparison["matched_geometry"] is None and comparison["maltose"] is None
        assert comparison["antibody"] < 0


@pytest.mark.parametrize(
    "defect, message",
    [
        ("budget", "normalization"),
        ("weight", "Restored stiffness"),
        ("atom", "coverage"),
        ("support", "support"),
        ("baseline", "control"),
        ("tail", "fraction"),
        ("complex", "Intact"),
        ("summary", "disagree"),
        ("singular", "singular receptor"),
        ("source", "geometry record"),
    ],
)
def test_inconsistent_record(saved, defect, message):
    observed = saved["panels"]["observed"]
    unit = observed["laws"]["unit12"]
    if defect == "budget":
        unit["cases"]["1ANF"]["scale"] *= 2
    elif defect == "weight":
        unit["restoration"]["states"]["1OMP"]["bridge_weight"] += 1
    elif defect == "atom":
        observed["inputs"]["1OMP"]["excluded"].pop()
    elif defect == "support":
        case = observed["laws"]["matched_count_5"]["cases"]["1ANF"]
        case["gained"] += 1
        case["lost"] += 1
    elif defect == "baseline":
        unit["cases"]["1ANF"]["unscaled_complexes"]["RS"]["wall"] *= 2
    elif defect == "tail":
        observed["range_check"]["inverse12"]["1ANF"]["outside12"] = 0.1
    elif defect == "complex":
        observed["range_check"]["unit12"]["full_RS"]["common_domains"] *= 1.1
    elif defect == "summary":
        observed["comparisons"]["unit12"]["domains"]["matched_geometry"] += 1
    elif defect == "singular":
        common = saved["panels"]["common"]
        common["laws"]["matched_binary_5"]["cases"]["1ANF"]["complexes"]["RS"] = {}
    elif defect == "source":
        saved["geometry_sha256"] = ""
    with pytest.raises(ValueError, match=message):
        study.verify(saved)


def test_range_assignments_and_replay():
    path = ranges.PRIOR.with_name("2026-12-26-mbp-range.json")
    data = json.loads(path.read_text())
    summary = ranges.verify(data)
    assert len(set(ranges.designs())) == 22
    assert list(summary["domains"]) == list(ranges.SHARES)
    for key in ranges.REPORTERS:
        rows = ranges.changes(data["results"], key)
        for p, comparisons in rows.items():
            assert len(comparisons) == (4 if p else 2)
            assert all(max(values) < 0 for values in comparisons.values())
            if p:
                result = summary[key][p]
                assert np.all(np.array(result["far"]) > result["near"])
    assert summary["domains"][0.15]["far"] == pytest.approx(
        [27.80842, 23.72562], abs=1e-5
    )
    assert summary["domains"][0.15]["near"] == pytest.approx(
        [0.27770, 0.30378], abs=1e-5
    )
    info = data["results"]["1ANF"]
    info["grid"][2]["share"] = 0.5
    with pytest.raises(ValueError, match="range assignment"):
        ranges.verify(data)
    info["grid"][2]["share"] = 0.01
    info["controls"]["gaussian8"]["RS"]["variance"]["wall"] /= 2
    with pytest.raises(ValueError, match="original response"):
        ranges.verify(data)


def test_switches_compare_like_assignments():
    a, b = ranges.KERNELS
    grid = {(a, a): (2, 3), (b, a): (5, 1), (a, b): (1, 9), (b, b): (2, 0)}
    assert ranges.spread(grid) == {"range": [4, 9], "near": [3, 9], "far": [3, 6]}
