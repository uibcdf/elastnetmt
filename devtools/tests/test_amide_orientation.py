"""NH-R4 controls on known displacements and offline replay of the diagnostic."""

import json
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import spearmanr

from devtools import amide_free as free
from devtools import amide_orientation as axes
from devtools import amide_orientation_score as score
from devtools import amide_orientation_study as study


def test_rigid_fields_and_finite_fits_agree_in_both_coordinate_systems():
    checks = axes.controls()
    for name in ("original", "transformed"):
        fits = checks[name]
        for fit in fits.values():
            assert fit["analytic_error"] < 1e-10 and fit["finite_error"] < 1e-7
        np.testing.assert_allclose(fits["whole"]["hinge"], [-0.5, 0.5], atol=1e-10)
        np.testing.assert_allclose(fits["left"]["hinge"], [0, 1], atol=1e-10)
        np.testing.assert_allclose(fits["right"]["hinge"], [-1, 0], atol=1e-10)
    saved = score.read()["controls"]["terminal"]
    assert len(saved) == 10
    for row, reference in zip(checks["terminal"], saved, strict=True):
        assert row["nullity"] == 6
        assert (row["length"], row["strength"]) == (
            reference["length"],
            reference["strength"],
        )
        np.testing.assert_allclose(row["stiffness"], reference["stiffness"])
        for name in ("whole", "centre"):
            fit = row["fits"][name]
            np.testing.assert_allclose(
                fit["variance"], reference["fits"][name]["variance"]
            )
            assert sum(fit["sum_over_sites_by_mode"]) == pytest.approx(
                sum(fit["variance"])
            )
    weakest = saved[-1]["fits"]
    assert np.mean(weakest["whole"]["variance"]) > 25 * np.mean(
        weakest["centre"]["variance"]
    )


def test_fits_extrapolate_and_ignore_rigid_contamination():
    basis = axes.ir.rigid_basis(axes.CENTRE, 3)
    rng = np.random.default_rng(72)
    x = rng.normal(size=(24, 3))
    sub = [1, 0, 3, 2]
    relative = axes.relative(basis, x, sub)
    np.testing.assert_allclose(basis[:12].T @ relative[:12], 0, atol=1e-13)
    assert np.linalg.norm(relative[12:] - x[12:]) > 0.1
    contaminated = x + basis @ rng.normal(size=(6, 3))
    np.testing.assert_allclose(
        axes.relative(basis, contaminated, sub[::-1]), relative, atol=1e-12
    )
    np.testing.assert_allclose(
        axes.relative(basis, relative, sub), relative, atol=1e-12
    )


def test_reference_uses_all_nodes_including_median_ties_and_no_observations():
    degree = np.array([8, 9, 7, 9, 8, 6, 6, 5, 8, 8, 9])
    refs = axes.references(degree)
    np.testing.assert_array_equal(refs["interior"], np.arange(2, 9))
    np.testing.assert_array_equal(refs["packed"], [0, 1, 3, 4, 8, 9, 10])
    np.testing.assert_array_equal(refs["whole"], np.arange(11))


def test_deformation_rotates_with_the_probes_and_translation_cancels():
    v = np.cos(axes.CENTRE)
    rotation = np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0]], float)

    def derivative(x, motion, q):
        rec = axes.probes(x, q)
        b = axes.ir.rigid_basis(x, 3)
        local = axes.relative(b, motion.reshape(-1, 1), [1, 3, 4, 5, 7])
        return axes.angular(rec, local)[:, :, 0]

    base = derivative(axes.CENTRE, v, np.eye(3))
    changed = derivative(
        axes.CENTRE @ rotation.T + [4, 2, 1], v @ rotation.T + [0, -1, 3], rotation
    )
    assert np.linalg.norm(base) > 0.1
    np.testing.assert_allclose(changed, base @ rotation.T, atol=1e-12)


def test_invalid_and_collinear_nodes_are_rejected():
    xyz = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 2]], float)
    basis = axes.ir.rigid_basis(xyz, 3)
    for nodes in ([0, 1], [0, 0, 3], [-1, 0, 1], [0, 1, 4], [0.5, 1, 3], [0, 1, 2]):
        with pytest.raises(ValueError, match="reference"):
            axes.relative(basis, np.eye(12), nodes)


def test_tied_lowest_block_and_seventh_null_mode():
    rec = axes.probes(axes.CENTRE, np.eye(3))
    b = axes.ir.rigid_basis(rec.xyz, 3)
    h = np.eye(24) - b @ b.T
    model = SimpleNamespace(get_force_constant_matrix=lambda: h)
    cell = axes.measure(rec, model, {"whole": rec.ca}, check_covariance=True)
    assert cell["first_count"] == 18
    fit = cell["fits"]["whole"]
    np.testing.assert_allclose(fit["first"], fit["variance"])
    h -= np.outer(h[0], h[0]) / h[0, 0]
    with pytest.raises(ValueError, match="spectrum"):
        axes.measure(rec, model, {"whole": rec.ca})


def test_underflow_does_not_set_the_ranks_and_families_get_one_vote_each():
    y = np.array([0.7, 0.8, 0.9])
    v = np.array([[2e4, 1e4, 0.5], [3e4, 1e4, 0.5]])
    x = score.orders(v, 1.0, 0.851)
    profile = score.profile(x, y, -v)
    assert profile["zeros"] == 4 and profile["spearman"] == pytest.approx(1)
    opposite = score.profile(x[:1], y, v[:1])
    groups = {"a": {"p": profile}, "b": {"p": opposite}}
    average = score.pooling(groups, ["a", "b"])["p"]
    assert average["spearman"] == pytest.approx(0) and average["zeros"] == 6


def test_changed_reference_variance_and_axes_are_rejected():
    donor = score.read()["donor"]
    for field in ("nodes", "variance", "first"):
        changed = deepcopy(donor)
        fit = changed["anm12"]["fits"]["interior"]
        fit[field][0] = -1
        with pytest.raises(ValueError):
            score.calibrate(changed)
    donor["anm12"]["degree"][0] += 1
    with pytest.raises(ValueError, match="network degrees"):
        score.calibrate(donor)


def test_archived_scores_and_soft_mode_contributions():
    pytest.importorskip("ackredit")
    data = score.read()
    replay = score.score(data)
    saved = json.loads(score.RESULT.read_text())
    for key in ("inputs", "scales", "scores"):
        assert replay[key] == saved[key]
    assert sum(map(len, data["panel"].values())) == 110
    for law, panels in replay["scores"].items():
        for key in ("primary", "without_fcch"):
            p = panels[key]
            for name in study.FITS:
                a, b = p[name + "_fixed"], p[name + "_recalibrated"]
                assert a["spearman"] == b["spearman"]
                assert a["mae"] > p["packing"]["mae"] > p["constant"]["mae"]
                assert a["spearman"] < p["packing"]["spearman"]
                assert a["zeros"] == b["zeros"] == 0
        assert set(panels["families"]) == set(free.panel())
    cases = replay["scores"]["anm12"]["detail"]["2LZJ"]
    for key in ("8", "15"):
        assert cases[key]["whole"]["first_share"] > 0.995
        assert cases[key]["interior"]["first_share"] < 2e-6
        assert cases[key]["packed"]["first_share"] < 1e-7


def test_measurement_and_credits_are_distinct_from_evaluation():
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("reading") as capture:
        archive = score.read()
        result = json.loads(score.RESULT.read_text())
        text = score.bibliography(archive, result)
    assert not capture.attribution.to_dict()["uses"]
    assert text == study.BASE.with_suffix(".bib").read_text().strip()
    for ref, _, _ in study.credits():
        assert ref["doi"] in text
    for case in free.panel().values():
        doi = "10.13018/BMR" + case["entry"]
        assert doi in text and doi not in json.dumps(archive["attribution"])
    use = next(
        item
        for item in archive["attribution"]["uses"]
        if item["item_id"] == "doi:10.1021/ja012750u"
    )
    use["roles"] = ["scientific_criterion"]
    with pytest.raises(ValueError, match="orientation source"):
        study.verify_credits(archive)
    archive["attribution"]["uses"].remove(use)
    with pytest.raises(ValueError, match="Incomplete attribution"):
        study.verify_credits(archive)


def test_fcch_uses_only_measured_positions_for_scoring():
    results = json.loads(score.RESULT.read_text())
    entry = json.loads(score.prior.PRED.read_text())["predictions"]["2LZJ"]
    mask = json.loads(score.prior.RESULT.read_text())["scores"]["families"]["2LZJ"][
        "mask"
    ]
    measured = [entry["mapping"]["positions"].index(p) for p in mask["selected"]]
    assert len(measured) == 71
    rows = score.read()["panel"]["2LZJ"]
    families = results["scores"]["anm12"]
    scale = free.calibration()["anm12"]["amplitude"]
    for key in ("interior", "packed"):
        rho = []
        for i, row in enumerate(rows):
            fit = row["models"]["anm12"]["fits"][key]
            v = np.asarray(fit["variance"])[measured]
            x = 0.851 ** (v / scale)
            rho.append(spearmanr(x, mask["observed"]).statistic)
            detail = families["detail"]["2LZJ"][str(i)][key]
            assert detail["mae"] == pytest.approx(np.abs(x - mask["observed"]).mean())
            assert detail["first_share"] == pytest.approx(
                sum(fit["first"][j] for j in measured) / v.sum()
            )
        assert families["families"]["2LZJ"][key + "_fixed"][
            "spearman"
        ] == pytest.approx(np.mean(rho))
