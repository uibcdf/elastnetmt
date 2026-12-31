"""NH-R6 geometric checks, data provenance and independent paired replay."""

import csv
from copy import deepcopy

import numpy as np
import pytest
from pyunitwizard.record import RecordError

from devtools import amide_direction as direction
from devtools import amide_direction_score as prior
from devtools import amide_linear as linear
from devtools import amide_linear_score as score
from devtools import amide_linear_study as study
from devtools import amide_order as nh


def test_two_orders_of_convergence_and_unit_policy():
    saved = score.read()["controls"]
    with study.puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        results = linear.controls()
        for name, order in (("rigid", 3), ("deformed", 2)):
            values = prior.degrees("linear.synthetic", saved, name)
            np.testing.assert_allclose(results[name], values, rtol=0, atol=1e-6)
            assert values[-2] / values[-1] == pytest.approx(2**order, rel=0.05)


def test_general_probe_matches_original_angular_jacobian():
    rng = np.random.default_rng(721)
    initial = rng.normal(size=(5, 3, 3))
    nitrogen = rng.normal(size=(5, 3))
    carbon = rng.normal(size=(5, 3))
    moves = rng.normal(size=(7, 5, 3, 3))
    u, jacobians = [], []
    for triad, n, c in zip(initial, nitrogen, carbon, strict=True):
        u.append(-nh.unit(nh.unit(triad[1] - n) + nh.unit(c - n)))
        jacobians.append(nh.jacobian(triad, n, c))
    q = initial - initial.mean(axis=1, keepdims=True)
    expected = np.einsum("sij,tsj->tsi", np.array(jacobians), moves.reshape(7, 5, 9))
    np.testing.assert_allclose(
        linear.tangent(q, moves, np.asarray(u)), expected, atol=1e-12
    )
    np.testing.assert_allclose(
        linear.tangent(q * 10, moves * 10, np.asarray(u)), expected, atol=1e-12
    )


def test_derivative_against_independent_central_fits_and_multiple_sites():
    rng = np.random.default_rng(13)
    initial = rng.normal(size=(3, 3, 3))
    probes = np.eye(3)
    d = rng.normal(size=(4, 3, 3, 3))
    h = 1e-5
    exact, first = linear.predict(initial, d, probes, [h, -h, 0])
    q = initial - initial.mean(axis=1, keepdims=True)
    np.testing.assert_allclose(
        (exact[0] - exact[1]) / (2 * h), linear.tangent(q, d, probes), atol=1e-7
    )
    np.testing.assert_allclose(exact[2], first[2], atol=1e-12)
    np.testing.assert_allclose(first[2], np.broadcast_to(probes, first[2].shape))


def test_degenerate_and_nonfinite_geometry_is_rejected():
    q = np.array([[[-1, 0, 0], [0, 0, 0], [1, 0, 0]]], float)
    u = np.array([[1, 0, 0]])
    with pytest.raises(ValueError, match="Degenerate"):
        linear.tangent(q, np.ones_like(q[None]), u)
    q[0, 0, 2] = np.nan
    with pytest.raises(ValueError, match="Nonfinite"):
        linear.tangent(q, np.ones_like(q[None]), u)


def test_ninety_degree_limit_is_a_property_of_the_linear_estimate():
    initial = np.array([[[-1, 0, 0], [0, 1, 0], [1, 0, 0]]], float)
    delta = -2 * initial[None]
    u = np.array([[1.0, 0, 0]])
    exact, approx = linear.predict(initial, delta, u, [1])
    assert direction.error(exact, approx).item() == pytest.approx(180)
    assert direction.error(approx, u).item() == pytest.approx(0)


def test_offline_table_and_primary_means():
    data = score.read()
    table, means = score.summarize(data)
    with study.BASE.with_suffix(".csv").open(newline="") as source:
        assert list(csv.DictReader(source)) == [
            {k: str(v) for k, v in row.items()} for row in table
        ]
    assert len(table) == 36
    out = means["whole"]["all"]
    assert out["linear"] == pytest.approx(12.88928, abs=5e-6)
    assert out["gap"] == pytest.approx(7.48803, abs=5e-6)
    assert out["change"] == pytest.approx(out["linear"] - out["finite"])
    for fit in linear.FITS:
        assert means[fit]["all"]["finite"] == pytest.approx(9.43117, abs=5e-6)
        assert means[fit]["terminal"]["gap"] > means[fit]["internal"]["gap"]
        assert means[fit]["all"]["gap_quarter"] < 0.5
    a = [r for r in table if r["fit"] == "whole" and r["region"] == "all"]
    assert sum(r["targets"] * r["sites"] for r in a) == 9981
    assert [r["code"] for r in a if r["change"] < 0] == ["2JUO"]


def test_site_records_bind_code_method_and_axes():
    code = "2L6B"
    data = score.read()["panel"][code]
    old = study.previous()[code]
    mapping = direction.mappings()[code]
    wrong = deepcopy(data)
    wrong["target"] = wrong["gap"]
    with pytest.raises(RecordError):
        list(score.rows(code, wrong, old, mapping))
    gap = prior.degrees("linear." + code, data, "gap")
    for values, reason in [
        (gap[:, :4], "dimensions"),
        (np.zeros_like(gap), "exceeds prediction gap"),
    ]:
        changed = dict(
            data, **direction.archive_errors("linear." + code, {"gap": values})
        )
        with pytest.raises(ValueError, match=reason):
            list(score.rows(code, changed, old, mapping))


def test_credits_are_detached_from_the_reader():
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("offline NH-R6") as cap:
        data = score.read()
        refs = prior.bibliography(data)
    assert not cap.attribution.to_dict()["uses"]
    assert refs.strip() == study.BASE.with_suffix(".bib").read_text().strip()
    assert all(ref["doi"] in refs for ref, _, _ in direction.credits())
    assert "10.13018/BMR" not in refs
