"""Offline controls for the held-out free-protein order experiment."""

import csv
import json
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import spearmanr

from devtools import amide_free as model
from devtools import amide_free_audit as audit
from devtools import amide_free_score as score
from devtools import amide_order as nh


def test_ubiquitin_scaling_and_reciprocal_degree():
    scale = model.calibration()["anm12"]
    assert (scale["median_order"], scale["n"]) == (0.851, 63)
    a = scale["amplitude"]
    raw = dict(degree=[23, 46], amplitude=[a, a * 2])
    result = model.orders(raw, scale)
    np.testing.assert_allclose(result["anm"], [0.851, 0.851**2])
    np.testing.assert_allclose(result["packing"], [0.851, np.sqrt(0.851)])
    with pytest.raises(ValueError, match="mobility"):
        model.orders(dict(raw, degree=[0, 1]), scale)


def test_free_mask_rejects_duplicates_and_distinguishes_absence():
    mapping = dict(offset=3, names=["ALA"] * 7, positions=[5, 6, 7, 8, 9])
    obs = [
        [4, "ALA", "0.4", ""],
        [5, "ALA", "0", "0.01"],
        [6, "ALA", "nan", "."],
        [7, "ALA", "1.1", "."],
        [9, "ALA", "1", ""],
    ]
    assert score.mask(mapping, obs) == dict(
        eligible=5,
        coverage=0.4,
        selected=[5, 9],
        observed=[0.0, 1.0],
        fit_errors=[0.01, None],
        absent=[8],
        invalid=[6, 7],
        ineligible=[4],
    )
    for bad in (obs[0], [8, "MET", "1", ""]):
        with pytest.raises(ValueError, match="Duplicate or mismatched"):
            score.mask(mapping, [*obs, bad])


def test_per_structure_metrics_and_ties_are_distinct_from_scoring_the_mean():
    y = np.array([0.7, 0.8, 0.8, 0.9])
    entry = dict(
        mapping=dict(positions=[4, 10, 15, 17]),
        structures=[
            dict(
                models={
                    "test": dict(
                        orders=dict(
                            anm=(y + shift).tolist(), packing=[0.8, 0.8, 0.75, 0.9]
                        )
                    )
                }
            )
            for shift in (-0.1, 0.1)
        ],
    )
    estimates = score.values(entry, "test", entry["mapping"]["positions"], 0.851)
    result = score.summarize(estimates, y)
    p = result["profiles"]
    assert p["constant"]["average"]["spearman"] is None
    assert p["anm"]["average"]["mae"] == pytest.approx(0.1)
    assert p["anm"]["ensemble_prediction"]["mae"] == pytest.approx(0)
    assert p["anm"]["mean_site_range"] == pytest.approx(0.2)
    rho = spearmanr(y, estimates["packing"][0]).statistic
    assert result["gain"]["rank"] == pytest.approx(1 - rho)
    assert p["half_packing"]["average"]["spearman"] == pytest.approx(rho)
    assert p["half_anm"]["average"]["iqr"] == pytest.approx(
        p["anm"]["average"]["iqr"] / 2
    )
    assert score.summarize({}, np.array([])) == {"n": 0}


def test_family_weights_omissions_coverage_and_undefined_rank():
    def family(n, gain):
        metrics = dict(mae=0.1, spearman=0.2, bias=0, iqr=0.05)
        cell = dict(
            n=n,
            gain=dict(mae=gain, constant=0.01, rank=0.08),
            profiles={k: dict(average=metrics) for k in score.METHODS},
        )
        return dict(mask={"coverage": 0.6}, anm12={"all": cell})

    first, *others = model.PRIMARY
    data = {first: family(120, 0.08), **{k: family(30, 0) for k in others}}
    data["unused"] = family(200, 1)
    result = score.aggregate(data, "anm12", "all")
    assert result["gain"]["mae"] == pytest.approx(0.02)
    assert result["omit"][first]["mae"] == 0
    assert result["rank_followup"] and not result["mae_followup"]
    data[first]["anm12"]["all"]["gain"]["rank"] = None
    assert score.aggregate(data, "anm12", "all")["rank_followup"] is None
    data[first]["mask"]["coverage"] = 0.599
    assert "unavailable" in score.aggregate(data, "anm12", "all")


def test_freeze_precedes_source_access(tmp_path, monkeypatch):
    path = tmp_path / "pred.json"
    path.write_bytes(score.PRED.read_bytes() + b" ")
    monkeypatch.setattr(
        "sys.argv", ["score", "--predictions", str(path), "--score", "unread", "unread"]
    )
    monkeypatch.setattr(
        score, "read_sources", lambda *args: pytest.fail("accessed observations")
    )
    with pytest.raises(ValueError, match="Changed frozen"):
        score.main()


def test_structural_inventory_and_prediction_integrity():
    pred, _ = score.read_frozen(score.PRED)
    assert sum(len(v["structures"]) for v in pred["predictions"].values()) == 110
    assert "targets" not in pred
    assert not set(model.PRIMARY) & set(model.SENSITIVITY)
    assert not {"5330", "5331", "15186", "15188", "6470"} & {
        r["entry"] for r in model.panel().values()
    }
    data = pred["predictions"]["2JUO"]
    assert data["mapping"]["offset"] == 0
    data["structures"][0]["models"]["anm12"]["orders"]["anm"][0] += 0.01
    with pytest.raises(AssertionError):
        score.verify(pred)
    data["structures"].reverse()
    with pytest.raises(ValueError, match="structure order"):
        score.verify(pred)
    pred["scales"]["anm12"]["median_order"] = 0.9
    with pytest.raises(ValueError, match="calibration"):
        score.verify(pred)


def test_missing_calibration_attribution_fails():
    pred = json.loads(score.PRED.read_text())
    uses = pred["attribution"]["uses"]
    use = next(u for u in uses if u["item_id"] == "doi:10.13018/BMR6470")
    use["context"]["use"] = "evaluation"
    with pytest.raises(ValueError, match="Missing source"):
        score.verify_credits(pred, "prediction")


@pytest.fixture(scope="module")
def replay():
    return audit.read()


def test_paired_sites_and_experimental_decision(replay):
    pred, result = replay
    families = result["scores"]["families"]
    assert [len(families[k]["mask"]["selected"]) for k in model.panel()] == [
        77,
        71,
        73,
        85,
        85,
        74,
    ]
    for law in ("anm12", "anm14"):
        primary = result["scores"]["primary"][law]["all"]
        assert all(families[k][law]["all"]["gain"]["mae"] < 0 for k in model.PRIMARY)
        assert primary["mae_followup"] is False and primary["rank_followup"] is False
        assert all(x["mae"] < 0 and x["rank"] < 0 for x in primary["omit"].values())
    gain = result["scores"]["primary"]["anm12"]["all"]["gain"]
    assert gain == pytest.approx(
        dict(mae=-0.09471, rank=-0.06399, constant=-0.09589), abs=5e-6
    )
    rows = list(score.table(pred, result))
    with model.BASE.with_suffix(".csv").open(newline="") as f:
        assert list(csv.DictReader(f)) == [
            {k: str(v) if v is not None else "" for k, v in row.items()} for row in rows
        ]
    assert len(rows) == 930
    with pytest.raises(ValueError, match="digest"):
        score.verify_result(pred, "0" * 64, result)


def test_scoring_audit_and_numerical_ties(replay):
    checked = audit.observations(*replay)
    assert checked == json.loads(
        model.BASE.with_name(model.BASE.name + "-audit.json").read_text()
    )
    assert checked["2LZJ"]["anm12"]["half_step_ties"] == {"anm": [8, 15], "packing": []}
    assert len(checked["5MWW"]["zero_zero"]) == 13
    contrast = checked["5MWW"]["anm12"]["excluding_zero_zero"]
    assert contrast["anm"]["mae"] < contrast["packing"]["mae"]


def test_irregular_motion_is_distinct_from_a_rigid_triplet_rotation():
    xyz = np.array([[0, 0, 0], [1, 0, 1], [0, 2, 0], [0, 1, 2], [0, 1, 3]], float)
    gradients = np.stack(
        [
            nh.jacobian(xyz[i - 1 : i + 2], xyz[i] - [0, 1, 0], xyz[i] - [1, 0, 1])
            for i in [1, 2, 3]
        ]
    )
    rec = SimpleNamespace(xyz=xyz, indices=np.arange(1, 4), derivatives=gradients)
    mode = np.cross([0.3, 0.4, 0.5], xyz) + [1, -2, 3]
    mode[4] += 100
    measured = np.array([True, True, False])
    aligned = audit.regional_motion(rec, mode, measured)
    assert aligned["nodes"] == 4
    assert aligned["rigid_share"] == pytest.approx(1.0)
    assert aligned["residual_angular_ratio"] < 1e-20
    mode[1, 0] += 1
    assert audit.regional_motion(rec, mode, measured)["residual_angular_ratio"] > 1e-3


def test_spectral_audit_has_the_same_inputs_and_variances(replay):
    spectral = json.loads(
        model.BASE.with_name(model.BASE.name + "-spectra.json").read_text()
    )
    assert spectral["inputs"] == {
        p.name: score.mb.digest(p) for p in (score.PRED, score.RESULT)
    }
    for code, entry in replay[0]["predictions"].items():
        rows = spectral["families"][code]
        assert [r["structure_index"] for r in rows] == list(
            range(len(entry["structures"]))
        )
        for row in rows:
            for law in nh.LAWS:
                assert row[law]["max_relative_error"] < 1e-6
                assert row[law]["max_order_difference"] < 1e-8
                assert 0 <= row[law]["mode_one_angular_share"] <= 1
    for i in (8, 15):
        row = spectral["families"]["2LZJ"][i]["anm12"]
        assert row["mode_one_angular_share"] > 0.995
        assert row["mode_one_region"]["nodes"] == 79
        assert row["mode_one_region"]["residual_angular_ratio"] < 1e-9


def test_combined_credits_are_detached_from_the_reader(replay):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("reading") as capture:
        text = score.bibliography(*replay)
    assert not capture.attribution.to_dict()["uses"]
    assert text.strip() == model.BASE.with_suffix(".bib").read_text().strip()
    for code, case in model.panel().items():
        assert "10.13018/BMR" + case["entry"] in text
        assert "10.2210/pdb" + code + "/pdb" in text
        assert case["publication"]["doi"] in text
