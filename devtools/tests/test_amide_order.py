"""Analytical, partition and replay checks for the independent NH-R1 pilot."""

import json

import numpy as np
import pytest

from devtools import amide_order as model
from devtools import amide_order_data as data
from devtools import amide_order_score as scoring

ROOT = data.PROTOCOL.with_name("2026-12-27-amide-order")
PRED = ROOT.with_name(ROOT.name + "-predictions.json")


def test_local_rotation_and_translation():
    triad = np.array([[-2.0, 0.5, 1], [0.4, -0.5, 0], [1.0, 1.0, 2]])
    n = np.array([0.5, 0.4, 0.8])
    c = np.array([-1.0, 0.1, 1])
    j = model.jacobian(triad, n, c)
    u = -model.unit(model.unit(triad[1] - n) + model.unit(c - n))
    for w in np.eye(3):
        np.testing.assert_allclose(j @ np.tile(w, 3), 0, atol=1e-13)
        np.testing.assert_allclose(
            j @ np.cross(w, triad).ravel(), np.cross(w, u), atol=1e-13
        )
        np.testing.assert_allclose(u @ j, 0, atol=1e-13)
    with pytest.raises(ValueError, match="Degenerate"):
        model.jacobian(np.arange(9).reshape(3, 3), n, c)


def test_covariance_contraction_and_length_ratio():
    rng = np.random.default_rng(19)
    xyz = rng.normal(size=(6, 3))
    jac = np.stack(
        [model.jacobian(xyz[i - 1 : i + 2], np.zeros(3), np.ones(3)) for i in (1, 4)]
    )
    rec = model.Receptor(None, None, xyz, np.array([1, 4]), jac, None, None, {})
    v = rng.normal(size=(18, 10))
    expected = [np.square(jac[i] @ v[s : s + 9]).sum() for i, s in enumerate((0, 9))]
    np.testing.assert_allclose(rec.amplitudes(v @ v.T), expected)
    np.testing.assert_allclose(
        model.jacobian(xyz[:3] * 10, np.zeros(3), np.ones(3) * 10), jac[0] / 10
    )


def test_calibration_maps_median_once_and_handles_tighter_coupling():
    bound = dict(amplitude=[1.0, 2.0, 3.0], degree=[6, 6, 6])
    free = dict(amplitude=[2.0, 4.0, 6.0], degree=[3, 3, 3])
    ref = model.scale(
        free, [1, 2, 3], {1: (0.9, None), 2: (0.8, None), 3: (0.75, None)}
    )
    result = model.predict(
        dict(A=free, B=free, heavy=bound, carbon=bound, footprint=bound), ref
    )
    assert result["A"][1] == pytest.approx(0.8)
    assert result["packing_heavy"][1] == pytest.approx(np.sqrt(0.8))
    delta = scoring.contrasts(result)
    np.testing.assert_allclose(delta["increment"], delta["heavy"])
    assert np.all(delta["increment"] > 0)
    with pytest.raises(ValueError, match="Decreased"):
        model.predict(
            dict(A=free, B=bound, heavy=free, carbon=bound, footprint=bound), ref
        )


def test_pairing_by_identity_and_missingness():
    mapping = dict(names=["ALA", "GLY", "TRP", "ILE", "HIS"], offset=2)
    rows = [
        [3, "ALA", "0", "0.02"],
        [4, "GLY", "1", "0"],
        [5, "TRP", "1.4", "0.2"],
        [6, "ILE", "?", "."],
        [7, "HIS", "nan", ""],
    ]
    out = model.observations(mapping, rows)
    assert out == model.observations(mapping, rows[::-1])
    assert out[3] == (0, 0.02)
    assert out[4] == (1, None)
    assert out[5][0] is out[6][0] is out[7][0] is None
    for invalid in [[3, "ALA", "0", ""], [2, "GLY", "1", ""], [4, "PHE", "0.2", ""]]:
        with pytest.raises(ValueError, match="NMR observation"):
            model.observations(mapping, rows + [invalid])


def test_equal_family_weights_and_coverage_gate():
    def cell(n, gain):
        rows = {k: dict(mae=0.1) for k in scoring.METHODS}
        rows["heavy"] = dict(mae=0.1 - gain)
        return dict(
            coverage=0.7, scores={"anm12": dict(all=dict(n=n, gain=gain, errors=rows))}
        )

    table = {"fkbp": cell(50, 0.02), "hbp": cell(100, 0.04), "hewl": cell(300, -0.3)}
    score = scoring.aggregate(table, "anm12")
    assert score["gain"] == pytest.approx(0.03)
    assert score["passes_pilot_rule"]
    table["hbp"]["coverage"] = 0.59
    assert "unavailable" in scoring.aggregate(table, "anm12")


def test_predictions_offline_and_pre_score_separation(monkeypatch):
    pred = json.loads(PRED.read_text())
    monkeypatch.setattr(model.msm, "convert", lambda *a, **kw: pytest.fail("new model"))
    with model.enm.pyunitwizard.context(standard_units=["pm", "ps", "kJ/mol"]):
        scoring.verify_predictions(json.loads(json.dumps(pred, sort_keys=True)))
    assert set(pred["design"]) == {"samples", "calibration", "target_sha256"}
    assert len(pred["design"]["calibration"]) == 63
    assert {
        i["id"]
        for i in pred["attribution"]["items"]
        if i["id"].startswith("doi:10.13018/")
    } == {"doi:10.13018/BMR6470"}
    pred["results"]["anm12"]["families"]["fkbp"]["orders"]["heavy"][0] *= 0.9
    with pytest.raises(AssertionError):
        scoring.verify_predictions(pred)


@pytest.fixture
def archives():
    return json.loads(PRED.read_text()), json.loads(
        ROOT.with_name(ROOT.name + "-results.json").read_text()
    )


def test_pair_replay_and_source_identity(archives):
    pred, result = archives
    scoring.verify_result(pred, model.mb.digest(PRED), result)
    scores = result["scores"]
    assert [len(scores["families"][name]["paired"]) for name in data.FAMILIES] == [
        70,
        122,
        84,
    ]
    assert scores["primary"]["anm12"]["gain"] == pytest.approx(-0.013530, abs=1e-6)
    for law, aggregate in scores["primary"].items():
        assert not aggregate["passes_pilot_rule"]
        for name in data.PRIMARY:
            cell = scores["families"][name]["scores"][law]["all"]
            assert cell["gain"] < 0
            assert cell["errors"]["heavy"]["mae"] > cell["errors"]["zero"]["mae"]
    assert scores["families"]["fkbp"]["missing"]["invalid_bound"] == [55]
    assert 55 not in scores["families"]["fkbp"]["paired"]
    assert (
        next(row[2] for row in result["targets"]["2DG3"] if row[0] == 55) == "110.750"
    )


def test_reordered_observations_preserve_pairing(archives):
    pred, result = archives
    targets = {k: list(reversed(v)) for k, v in result["targets"].items()}
    for family in data.FAMILIES:
        assert (
            scoring.paired(pred, targets, family)
            == result["scores"]["families"][family]
        )
    with pytest.raises(ValueError, match="panel"):
        scoring.evaluate(pred, targets)


def test_invalid_input_and_changed_experimental_data(archives):
    pred, result = archives
    digest = model.mb.digest(PRED)
    with pytest.raises(ValueError, match="digest"):
        scoring.verify_result(pred, "wrong", result)
    result["targets"]["3G7X"][0][2] = "0.3"
    with pytest.raises(ValueError, match="panel"):
        scoring.verify_result(pred, digest, result)
    pred["design"]["samples"]["3GAQ"]["order_list"] = "1"
    with pytest.raises(ValueError, match="sample"):
        scoring.verify_predictions(pred)


def test_temperature_in_kelvin_and_radius_identity(archives):
    pred, _ = archives
    q = pred["design"]["samples"]["2DG3"]
    q["temperature"] = data.quantity(298.15, "kelvin", "temperature")
    data.verify_samples(pred["design"]["samples"])
    pred["radii"]["anm12"] = data.quantity(14.0, "angstrom", "anm12")
    with pytest.raises(ValueError, match="anm12"):
        scoring.verify_predictions(pred)
    q["temperature"] = data.quantity(307.0, "kelvin", "temperature")
    with pytest.raises(ValueError, match="temperature"):
        data.verify_samples(pred["design"]["samples"])


def test_refuse_missing_score_and_experimental_credits(archives):
    pred, result = archives
    digest = model.mb.digest(PRED)
    result["scores"]["primary"]["anm12"]["gain"] = 1
    with pytest.raises(ValueError, match="evaluation"):
        scoring.verify_result(pred, digest, result)
    use = next(u for u in result["attribution"]["uses"] if "BMR16931" in u["item_id"])
    use["roles"] = ["scientific_background"]
    with pytest.raises(ValueError, match="source"):
        scoring.verify_credits(result, "evaluation")


def test_replayed_ackredit_attributions_do_not_log_new_science(archives):
    provider = pytest.importorskip("ackredit")
    pred, result = archives
    with provider.capture("reader") as capture:
        assert (
            scoring.bibliography(pred, result).strip()
            == ROOT.with_suffix(".bib").read_text().strip()
        )
    assert not capture.attribution.to_dict()["uses"]
    with provider.capture("nested") as outer:
        for _ in range(2):
            with provider.capture("evaluation") as inner:
                data.credit("evaluation")
            assert len(inner.attribution.to_dict()["items"]) == 9
    assert len(outer.attribution.to_dict()["items"]) == 9


def test_audit_csv_checks_every_pair_and_both_cutoffs(archives):
    import csv

    from devtools import amide_order_audit as audit

    pred, result = archives
    records = list(audit.paired_table(pred, result))
    with ROOT.with_suffix(".csv").open() as src:
        assert list(csv.DictReader(src)) == [
            {k: str(v) for k, v in row.items()} for row in records
        ]
    assert len(records) == 2 * (70 + 122 + 84)
    assert all(r["increment"] >= -1e-8 for r in records)
    assert all(
        r["sequence_position"] == r["pdb_position"] + 2
        for r in records
        if r["family"] == "hbp"
    )


def test_deposit_audit_selects_one_backbone_list():
    from devtools import amide_order_audit as audit

    keys = "Entry_ID Entity_ID Order_parameter_list_ID Atom_ID Seq_ID Comp_ID Order_param_val Order_param_val_fit_err".split()
    lines = ["_Order_param." + k for k in keys] + [
        "1 1 1 CG 10 VAL .82 .2",
        "1 1 2 N 10 VAL .7 .",
        "stop_",
    ]
    assert audit.source_rows(lines, "1", "2") == [[10, "VAL", ".7", ""]]
    with pytest.raises(ValueError, match="truncated"):
        audit.source_rows(lines[:-1], "1", "2")
    with pytest.raises(ValueError, match="entry"):
        audit.source_rows(lines, "2", "2")
