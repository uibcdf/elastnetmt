"""Check the 1TCD calculations offline and on small independent networks."""

import json
from itertools import combinations

import numpy as np
import pytest

from devtools import interface_resolution as study

RECORD = study.PRIOR.with_name("2026-12-27-1tcd-interface.json")


@pytest.fixture
def saved():
    return json.loads(RECORD.read_text())


def test_scalar_partner_simple_series_and_chain_order():
    # Both pairs are connected by a spring, with one cross edge per endpoint.
    laplacian = np.array(
        [[2, -1, -1, 0], [-1, 2, 0, -1], [-1, 0, 2, -1], [0, -1, -1, 2]], dtype=float
    )
    points = np.array([[0.0, 0.0, 0.0], [2.0, 1.0, 0.0]])
    q = study.rigid_basis(points, 1)
    for axis in ([0, 1, 2, 3], [3, 2, 1, 0]):
        matrix = laplacian[np.ix_(axis, axis)]
        reduced, cov = study.relaxed(matrix, 2, q)
        np.testing.assert_allclose(reduced, (4 / 3) * np.array([[1, -1], [-1, 1]]))
        projected = study.project(np.linalg.pinv(matrix)[:2, :2], q)
        np.testing.assert_allclose(projected, cov)
        assert study.distances(cov, points, np.array([[0, 1]]), 1)[0] == pytest.approx(
            0.75
        )


def test_rotations_change_raw_blocks_but_preserve_distances():
    xyz = np.array([[0.0, 1.0, 2.0], [1.0, 0.0, 0.0], [0.0, 0.0, 3.0], [4.0, 0.0, 0.0]])
    pairs = np.array(list(combinations(range(4), 2)))
    q = study.rigid_basis(xyz, 3)
    np.testing.assert_allclose(q.T @ q, np.eye(6), atol=1e-12)
    cov = np.diag(np.arange(1.0, 13.0))
    projected = study.project(cov, q)
    with_rigid = cov + q @ np.diag(np.arange(6)) @ q.T
    assert np.trace(with_rigid) > np.trace(projected)
    np.testing.assert_allclose(study.project(with_rigid, q), projected, atol=1e-12)
    expected = study.distances(with_rigid, xyz, pairs, 3)
    np.testing.assert_allclose(study.distances(projected, xyz, pairs, 3), expected)
    rotation = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    transform = np.kron(np.eye(4), rotation)
    moved = xyz @ rotation.T + np.array([3.0, -4.0, 2.0])
    after = study.project(transform @ cov @ transform.T, study.rigid_basis(moved, 3))
    np.testing.assert_allclose(study.distances(after, moved, pairs, 3), expected)
    with pytest.raises(ValueError, match="rotation"):
        study.rigid_basis(np.zeros((3, 3)), 3)


def test_zero_relative_variance_is_not_a_usable_measurement():
    with pytest.raises(ValueError, match="distance"):
        study.score(np.array([0]), np.ones(1), np.ones(1))


def test_offline_check_under_different_units(saved, monkeypatch):
    monkeypatch.setattr(
        study.msm, "convert", lambda *_a, **_k: pytest.fail("read input")
    )
    monkeypatch.setattr(study, "network", lambda *_a: pytest.fail("new solve"))
    with study.puw.context(standard_units=["pm", "ps", "kJ/mol"]):
        study.verify(json.loads(json.dumps(saved, sort_keys=True)))
    for law, panel in saved["results"].items():
        assert set(panel) == {"A", "B"}
        for ch, cell in panel.items():
            assert cell["swap_error"] < study.ATOL
            if law.startswith("gnm"):
                assert cell["gnm_control"]["centred_increases"] == 0
                assert cell["gnm_control"]["raw_increases"] > 180
            assert (
                cell["supports"]["common_edges"]
                == panel["A"]["supports"]["common_edges"]
            )


@pytest.mark.parametrize(
    "field",
    [
        "relaxed",
        "weight",
        "nominal",
        "projection_error",
        "mean_square_error",
        "gap",
        "mean",
    ],
)
def test_reject_invalid_measurements(saved, field):
    saved["results"]["anm12"]["B"]["rows"]["binary.relaxed"][field] = np.nan
    with pytest.raises(ValueError):
        study.verify(saved)


def test_reject_different_interface_and_coverage(saved):
    cell = saved["results"]["anm14"]["A"]
    cell["supports"]["common_edges"].pop()
    with pytest.raises(ValueError, match="common support"):
        study.verify(saved)
    del saved["results"]["anm12"]["B"]
    with pytest.raises(ValueError, match="Missing receptor"):
        study.verify(saved)


def test_no_substitution_for_missing_model(saved):
    cell = saved["results"]["anm12"]["A"]
    del cell["rows"]["footprint.relaxed"]
    with pytest.raises(ValueError, match="Incomplete"):
        study.verify(saved)


def test_reject_changed_source_and_swapped_labels(saved):
    saved["results"]["gnm10"]["A"]["swap_error"] = 0.5
    with pytest.raises(ValueError, match="exchanged"):
        study.verify(saved)
    saved["sha256"] = "unknown"
    with pytest.raises(ValueError, match="sources"):
        study.verify(saved)


def test_ackredit_roles_and_detached_bibliography(saved):
    provider = pytest.importorskip("ackredit")
    with provider.capture("reader") as capture:
        bib = study.bibliography(saved)
        assert bib.strip() == RECORD.with_suffix(".bib").read_text().strip()
    assert not capture.attribution.to_dict()["uses"]
    with provider.capture("reused") as outer:
        for _ in range(2):
            with provider.capture("calibration") as run:
                study.credit_sources()
            assert {x["id"] for x in run.attribution.to_dict()["items"]} == {
                "doi:" + doi for doi, *_ in study.ARTICLES
            }
    assert len(outer.attribution.to_dict()["items"]) == 2
    use = next(
        u
        for u in saved["attribution"]["uses"]
        if u["item_id"] == "doi:10.1186/1472-6807-10-26"
    )
    use["context"]["implementation"] = "reproduction"
    with pytest.raises(ValueError, match="credit"):
        study.verify(saved)


def test_distance_and_mean_errors_are_distinct(saved):
    main = study.summarize(saved)
    control = study.summarize(saved, "gnm10")
    for ch in "AB":
        scores = main[ch]["models"]
        assert (
            scores["binary.relaxed"]["gap_points"]
            < scores["ca.relaxed"]["gap_points"]
            < scores["footprint.relaxed"]["gap_points"]
        )
        assert scores["count.raw"]["effect_percent"] == pytest.approx(
            {"A": -43.6584, "B": -43.4367}[ch], abs=1e-4
        )
        scores = control[ch]["models"]
        assert (
            scores["ca.relaxed"]["gap_points"] < scores["binary.relaxed"]["gap_points"]
        )
        assert (
            scores["ca.relaxed"]["pair_rms_percent"]
            > scores["binary.relaxed"]["pair_rms_percent"]
        )


def test_detect_changed_primary_variances(saved):
    saved["results"]["anm12"]["A"]["pair_variances"]["binary.relaxed"][0] *= 0.5
    with pytest.raises(ValueError, match="primary pair"):
        study.verify(saved)


def test_transfer_uses_same_dimer_for_both_sides(saved):
    study.verify(saved)
    for panel in saved["results"].values():
        for ch, other in (("A", "B"), ("B", "A")):
            for name, row in panel[ch]["transferred"].items():
                assert (
                    row["weight"] == panel[other]["rows"][name + ".relaxed"]["weight"]
                )
                assert row["projection_error"] < study.ATOL
    a = saved["results"]["anm12"]["A"]
    a["transferred"]["binary"]["weight"] = a["rows"]["binary.relaxed"]["weight"]
    with pytest.raises(ValueError, match="transferred weight"):
        study.verify(saved)


def test_primary_ranking_survives_each_reporter_omission(saved):
    for result in study.summarize(saved).values():
        limits = result["omissions"]
        for score in ("pair_rms_percent", "gap_points"):
            assert limits["binary.relaxed"][score][1] < limits["ca.relaxed"][score][0]
            assert (
                limits["ca.relaxed"][score][1] < limits["footprint.relaxed"][score][0]
            )


def test_reject_valid_record_for_another_contact_cutoff(saved):
    saved["radii"]["contact"] = study.QuantityRecord.from_quantity(
        study.puw.quantity(5, "angstrom"), field="interface.contact", unit="angstrom"
    ).to_dict()
    with pytest.raises(ValueError, match="cutoff"):
        study.verify(saved)


def test_reject_lost_interchain_contact(saved):
    saved["mapping"]["contacts"].pop()
    with pytest.raises(ValueError, match="mapping"):
        study.verify(saved)
