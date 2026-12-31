"""Test signed changes at fixed distance totals and the two-protein replay."""

import json

import numpy as np
import pytest

from devtools import bridge_weight as study


@pytest.fixture
def saved():
    record = study.PRIOR.with_name("2026-12-27-bridge-weight.json")
    return json.loads(record.read_text())


def test_symmetric_transfer_uses_the_limiting_class_of_each_interval():
    # Intervals 0 and 2 have both classes. The last has only non-bridges.
    ids = np.array([0, 0, 1, 1, 4, 4, 5, 5, 6])
    w = np.array([10, 20, 8, 2, 4, 1, 15, 20, 20]) / 100
    np.testing.assert_allclose(
        study.masses(w, ids), [[0.30, 0.10], [0, 0], [0.05, 0.35], [0.20, 0]]
    )
    limits = study.bounds(study.masses(w, ids))
    assert limits == pytest.approx(
        dict(from_bridges=0.45, to_bridges=0.35, symmetric=0.15, mixed=2)
    )
    delta, budget, _, _ = study.directions(w, ids)
    np.testing.assert_allclose(budget, [2 / 3, 0, 1 / 3, 0])
    for sign in (-1, 1):
        new = study.move(w, ids, sign * 0.03, delta, budget)
        np.testing.assert_allclose(
            study.masses(new, ids) - study.masses(w, ids),
            sign * np.array([[-0.02, 0.02], [0, 0], [-0.01, 0.01], [0, 0]]),
            atol=1e-15,
        )
        assert study.ds.variation([new, w]) == pytest.approx(0.03)
        assert new[-1] == w[-1]
        for label in (0, 1, 4, 5):
            first, second = new[ids == label] / w[ids == label]
            assert first == pytest.approx(second)
    with pytest.raises(ValueError, match="remove a contact"):
        study.move(w, ids, -0.16, delta, budget)


def test_radial_control_keeps_the_same_moved_weight_in_each_interval():
    ids = np.array([0, 1, 0, 1, 0, 2, 2, 3, 3])
    inverse = np.array([4.0, 3, 1, 8, 2, 8, 7, 6, 4])
    w = inverse / inverse.sum()
    halves = study.split_halves(ids, inverse)
    np.testing.assert_array_equal(halves, [1, 2, 0, 3, 0, 5, 4, 7, 6])
    delta, budget, radial, limit = study.directions(w, ids, inverse)
    assert limit > 0.01
    direct = study.move(w, ids, 0.01, delta, budget)
    control = study.move(w, ids, 0.01, radial, budget, radial=True)
    np.testing.assert_allclose(study.masses(control, ids), study.masses(w, ids))
    assert np.all((control > w) == (halves % 2 == 1))
    for interval in (0, 1):
        mask = ids // 2 == interval
        assert np.abs(control - w)[mask].sum() == pytest.approx(
            np.abs(direct - w)[mask].sum()
        )
    negative = study.move(w, ids, -0.01, radial, budget, radial=True)
    np.testing.assert_allclose(negative + control, 2 * w)
    assert control @ (1 / np.sqrt(inverse)) < negative @ (1 / np.sqrt(inverse))


def test_empty_intervals_and_infeasible_controls():
    w = np.array([0.2, 0.3, 0.5])
    with pytest.raises(ValueError, match="No mixed interval"):
        study.directions(w, np.array([0, 2, 5]))
    with pytest.raises(ValueError, match="No room"):
        study.directions(w, np.array([0, 1, 2]), w)
    ids = np.array([0, 1, 2])
    with pytest.raises(ValueError, match="both classes"):
        study.direction(w, ids, np.array([0.0, 1.0]))
    delta, budget, _, _ = study.directions(w, ids)
    with pytest.raises(AssertionError):
        study.move(w, ids, 0.01, delta, budget, radial=True)


def test_feasibility_calculated_without_new_structures(monkeypatch):
    monkeypatch.setattr(study.ds, "prepare", lambda *_: pytest.fail("New inputs"))
    plan = study.limits(study.read_prior())
    np.testing.assert_array_equal(
        study.ds.read_lengths("intervals", plan["intervals"]), [1, 2, 4]
    )
    caps = plan["capacities"]
    assert all(len(x) == 5 for x in caps.values())
    failures = [
        (code, spec["target"])
        for code, rows in caps.items()
        for spec in rows
        if spec["symmetric"] <= study.MAIN
    ]
    assert failures == [("4AKE", "gaussian8")]
    assert (
        min(item["symmetric"] for rows in caps.values() for item in rows) > study.SMALL
    )
    assert next(item for item in caps["4AKE"] if study.primary(item))[
        "symmetric"
    ] == pytest.approx(0.016376519, abs=1e-9)


def test_offline_replay_keeps_missing_geometry_separate_from_coupling(
    saved, monkeypatch
):
    monkeypatch.setattr(study.ds, "prepare", lambda *_: pytest.fail("New inputs"))
    monkeypatch.setattr(study.ds, "solve", lambda *_: pytest.fail("New projections"))
    assert set(study.verify(saved)) == {"MBP", "AdK"}
    assert study.verify(saved) == study.verify(
        json.loads(json.dumps(saved, sort_keys=True))
    )
    for kernel in study.ds.KERNELS:
        row = study.changes(saved, "AdK", kernel, target="gaussian8")
        assert row["A"] is None and row["geometry"] is None
        assert all(row[k] is not None for k in ("B", "C", "ligand"))
        small = study.changes(saved, "AdK", kernel, target="gaussian8", label="small")
        assert all(v is not None for v in small.values())
    refs = {x["id"] for x in saved["attribution"]["items"]}
    assert refs == {
        x["id"] for x in json.loads(study.PRIOR.read_text())["attribution"]["items"]
    }


@pytest.mark.parametrize(
    "defect,reason",
    [
        ("budget", "settings"),
        ("omitted", "Missing signed"),
        ("capacity", "capacity"),
        ("class", "bridge fraction"),
        ("moved", "moved weight"),
        ("intact", "Intact complex"),
        ("unavailable", "Infeasible"),
        ("zero", "Original response"),
        ("convexity", "convexity"),
        ("spectrum", "Extra free"),
        ("site", "ligand comparison"),
    ],
)
def test_inconsistent_comparison(saved, defect, reason):
    first = study.ds.KERNELS[0]
    primary = next(x for x in saved["results"]["1AKE"] if study.primary(x["design"]))
    rows = primary["laws"][first]
    if defect == "budget":
        saved["distant_fraction"] = 0.30
    elif defect == "omitted":
        rows["small"].pop("plus")
    elif defect == "capacity":
        primary["design"]["symmetric"] += 0.01
    elif defect == "class":
        rows["radial"]["minus"]["bridge_share"] -= 0.001
    elif defect == "moved":
        rows["main"]["plus"]["variation"] = 0.03
    elif defect == "intact":
        rows["main"]["minus"]["intact"]["RB"]["nmp_core"] *= 1.1
    elif defect == "unavailable":
        gaussian = next(
            x for x in saved["results"]["4AKE"] if x["design"]["target"] == "gaussian8"
        )
        gaussian["laws"][first]["main"] = rows["main"]
    elif defect == "zero":
        rows["zero"]["states"]["RB"]["variance"]["domains"] *= 0.9
    elif defect == "convexity":
        rows["small"]["minus"]["states"]["RS"]["variance"]["domains"] *= 0.5
    elif defect == "spectrum":
        rows["small"]["minus"]["states"]["RS"].update(variance=None, nullity=7)
    elif defect == "site":
        rows["small"]["plus"]["states"].pop("RB")
    with pytest.raises(ValueError, match=reason):
        study.verify(saved)


def test_recorded_signed_effects_on_matched_loads(saved):
    for family in ("MBP", "AdK"):
        for kernel in study.ds.KERNELS:
            direct = study.changes(saved, family, kernel)
            control = study.changes(saved, family, kernel, label="radial")
            for state in ("A", "B", "C"):
                assert direct[state]["minus"] > 0 > direct[state]["plus"]
                assert abs(direct[state]["half"]) > abs(control[state]["half"])
            assert direct["ligand"]["minus"] < 0 < direct["ligand"]["plus"]
    inverse = study.ds.KERNELS[0]
    mbp = study.changes(saved, "MBP", inverse)
    wall = study.changes(saved, "MBP", inverse, reporter="wall")
    assert abs(mbp["geometry"]["half"]) < 0.003
    assert wall["geometry"]["half"] == pytest.approx(0.11233, abs=1e-5)
    adk = study.changes(saved, "AdK", inverse)
    assert adk["A"] == pytest.approx(
        dict(minus=66.3596, plus=-28.1199, half=-47.23974), abs=1e-4
    )
    alternate = study.changes(saved, "AdK", inverse, ligand="RB")
    assert alternate["geometry"] == adk["geometry"]
    assert alternate["ligand"]["half"] == pytest.approx(0.859205, abs=1e-6)
    assert study.changes(saved, "AdK", inverse, reporter="lid_core")["A"]["half"] > 0


def test_transfer_of_a_fixed_fraction_of_bridge_weight(saved):
    for rows in saved["results"].values():
        for row in rows:
            for law in row["laws"].values():
                base = law["zero"]["bridge_share"]
                for sign, factor in study.SIGNS.items():
                    entry = law["relative"][sign]
                    assert entry["bridge_share"] == pytest.approx(
                        base * (1 + 0.05 * factor), abs=1e-12
                    )
                    assert entry["variation"] == pytest.approx(base * 0.05, abs=1e-12)
    for k in study.ds.KERNELS:
        effect = study.changes(saved, "AdK", k, label="relative", target="gaussian8")
        assert effect["geometry"] is not None
