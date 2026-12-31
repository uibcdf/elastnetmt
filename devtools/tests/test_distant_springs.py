"""Verify the two-protein distance and interdomain calibration."""

import json

import numpy as np
import pytest
from pyunitwizard.record import RecordError

from devtools import distant_springs as study


@pytest.fixture
def saved():
    record = study.PRIOR.with_name("2026-12-27-distant-springs.json")
    return json.loads(record.read_text())


@pytest.mark.parametrize(
    "control, expected",
    [
        ("free", [0, 0, 0, 0, 0, 0, 0]),
        ("bridges", [0, 1, 0, 1, 0, 1, 1]),
        ("distance", [0, 0, 0, 0, 1, 1, 4]),
        ("joint", [0, 1, 0, 1, 2, 3, 9]),
    ],
)
def test_group_constraints_and_preserved_ratios(control, expected):
    # Distances at 12.x, 13.x, 14.x and 20.x Å, with empty intervals between.
    labels = study.group_ids(np.array([0, 1, 2, 3, 4, 5, 17]), control, 2)
    np.testing.assert_array_equal(labels, expected)
    w = np.array([[1, 2, 3, 4, 5, 7, 8], [2, 2, 6, 8, 9, 2, 1]]) / 30
    for target, goal in zip(
        ("mean", *study.KERNELS), (w.mean(axis=0), *w), strict=True
    ):
        result = study.match(w, labels, target)
        np.testing.assert_allclose(result.sum(axis=1), 1, atol=1e-14)
        for value in set(expected):
            indices = np.flatnonzero(labels == value)
            group = result[:, indices]
            np.testing.assert_allclose(
                group.sum(axis=1), goal[indices].sum(), atol=1e-14
            )
            np.testing.assert_allclose(
                group / group[:, [0]], w[:, indices] / w[:, indices[:1]]
            )
        if control == "free":
            np.testing.assert_allclose(result, w)


def test_weights_retain_support_symmetry_and_budget():
    near = np.zeros((4, 4))
    near[0, 1] = near[1, 0] = 1
    far = np.where(np.triu(near == 0, 1))
    w = study.make_matrix(near, far, np.arange(1, 6) / 15, 0.3, 100)
    assert w[0, 1] == 70 and near[0, 1] == 1
    np.testing.assert_allclose(w[far], [2, 4, 6, 8, 10])
    np.testing.assert_array_equal(w, w.T)
    np.testing.assert_array_equal(w > 0, ~np.eye(4, dtype=bool))
    assert np.triu(w, 1).sum() == pytest.approx(100)
    with pytest.raises(ValueError, match="positive support"):
        study.match(np.array([[1.0, 0.0], [0.5, 0.5]]), np.array([0, 1]), "mean")


def test_pair_variation_can_be_hidden_by_coarse_bins():
    w = np.array([[0.1, 0.4, 0.5], [0.4, 0.1, 0.5]])
    assert study.variation(w) == pytest.approx(0.3)
    assert study.variation(study.totals(w, np.array([0, 0, 1]))) == 0


def test_distance_matching_survives_width_target_and_pose_controls(saved):
    for panel in saved["panels"].values():
        bound = next(
            case["input"]
            for case in panel["cases"].values()
            if case["input"]["coupling"]
        )
        for ligand in bound["coupling"]:
            for reporter in bound["reporters"]:
                series = study.contrasts(panel, reporter, ligand)
                for (control, width, target, share), result in series.items():
                    if control == "distance":
                        bridges = series["bridges", 2, target, share]
                        assert np.all(np.array(result["gaps"]) < bridges["gaps"])
    mbp = study.contrasts(saved["panels"]["MBP"])
    assert mbp["free", 2, "mean", 0.15]["gaps"] == pytest.approx(
        [27.772825, 23.725624], abs=1e-6
    )
    assert mbp["distance", 2, "mean", 0.15]["gaps"] == pytest.approx(
        [0.639852, 0.113216], abs=1e-6
    )
    # More constraints do not guarantee a smaller gap for each response.
    assert (
        mbp["joint", 2, "mean", 0.50]["gaps"][1]
        > mbp["distance", 2, "mean", 0.50]["gaps"][1]
    )
    adk = saved["panels"]["AdK"]
    assert study.contrasts(adk)["distance", 2, "mean", 0.15]["gaps"] == pytest.approx(
        [0.400972, 0.115351], abs=1e-6
    )
    assert study.contrasts(adk, ligand="RB")["distance", 2, "mean", 0.15]["gaps"][
        1
    ] == pytest.approx(0.092895, abs=1e-6)


def test_original_sources_checked_before_parsing(tmp_path):
    other = tmp_path / "1AKE.cif"
    other.write_bytes(b"other input")
    with pytest.raises(ValueError, match="1AKE"):
        study.ak.prepare("1AKE", other)


def test_length_records_follow_explicit_units_and_fields():
    with study.puw.context(standard_units=["pm", "ns", "kcal/mol"]):
        widths = study.length_record("intervals", [1.0, 2.0, 4.0])
        assert widths["manifest"]["unit"] == "angstrom"
    with study.puw.context(standard_units=["nm", "ps", "kJ/mol"]):
        np.testing.assert_array_equal(
            study.read_lengths("intervals", widths), [1, 2, 4]
        )
        with pytest.raises(RecordError):
            study.read_lengths("boundary", widths)


def test_replay_and_method_credits(saved, monkeypatch):
    monkeypatch.setattr(study, "prepare", lambda *_: pytest.fail("New molecular input"))
    monkeypatch.setattr(study, "solve", lambda *_: pytest.fail("New projection"))
    summary = study.verify(saved)
    assert study.verify(json.loads(json.dumps(saved, sort_keys=True))) == summary
    ids = {item["id"] for item in saved["attribution"]["items"]}
    assert {
        "doi:10.1016/S0006-3495(01)76033-X",
        "doi:10.1063/1.3013558",
        "doi:10.1073/pnas.0902159106",
        "doi:10.1063/1.4936132",
        "doi:10.1016/S0969-2126(96)00018-4",
        "doi:10.1016/0022-2836(92)90582-5",
        "doi:10.1021/bi00159a003",
        "doi:10.1016/S0969-2126(97)00253-0",
    } <= ids
    assert "doi:10.1088/1478-3975/ac50ba" not in ids
    assert any(key.startswith("software:molsysmt:") for key in ids)
    for family in summary:
        panel = saved["panels"][family]
        assert len(study.contrasts(panel)) == 30
        for control in study.CONTROLS:
            assert len(summary[family][control]) == 2


@pytest.mark.parametrize(
    "defect, reason",
    [
        ("budget", "budget"),
        ("coverage", "positions"),
        ("source", "sources"),
        ("histogram", "distribution"),
        ("variation", "variation"),
        ("bridge", "bridge"),
        ("condition", "Incomplete"),
        ("selection", "atom map"),
        ("grid", "grid"),
        ("units", "convention"),
        ("spectrum", "Extra free"),
        ("projection", "Intact"),
        ("prior", "Original response"),
    ],
)
def test_damaged_record(saved, defect, reason):
    panel = saved["panels"]["AdK"]
    case = panel["cases"]["1AKE"]
    row = case["grid"][2]["responses"]["gaussian8"]
    if defect == "budget":
        panel["budget"] += 1
    elif defect == "coverage":
        case["input"]["anchors"]["domains"][1].pop()
    elif defect == "source":
        saved["sha256"]["1AKE"] = ""
    elif defect == "histogram":
        case["fine_counts"][0] -= 1
    elif defect == "variation":
        case["grid"][0]["pair_variation"] = 0.0
    elif defect == "bridge":
        row["bridge_share"] += 0.01
    elif defect == "condition":
        row["states"].pop("RB")
    elif defect == "selection":
        case["input"]["nodes"]["S"].pop()
    elif defect == "grid":
        case["grid"][0]["target"] = "gaussian8"
    elif defect == "units":
        saved["intervals"] = study.length_record("intervals", [1, 3, 4])
    elif defect == "spectrum":
        row["states"]["RS"].update(nullity=7, variance=None)
    elif defect == "projection":
        row["intact"]["RB"]["domains"] *= 2
    elif defect == "prior":
        reference = saved["panels"]["MBP"]["cases"]["1OMP"]["grid"][0]
        reference["responses"]["inverse_all"]["states"]["R"]["variance"]["domains"] *= 2
    with pytest.raises(ValueError, match=reason):
        study.verify(saved)
