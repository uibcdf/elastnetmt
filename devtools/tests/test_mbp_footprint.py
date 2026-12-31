"""Controls for the mobile antibody and internal spring comparison."""

import json
from pathlib import Path

import numpy as np
import pytest

from devtools import mbp_footprint as fp


@pytest.fixture
def saved():
    path = (
        Path(__file__).resolve().parents[2]
        / "devguide/validation/2026-12-26-footprint.json"
    )
    return json.loads(path.read_text())


def test_spectral_projection_and_spring_sensitivity_agree_with_direct_solve():
    rng = np.random.default_rng(725)
    xyz = rng.normal(size=(8, 3))
    domains = (np.arange(4), np.arange(4, 8))
    i, j = np.triu_indices(len(xyz), k=1)
    directions = xyz[i] - xyz[j]
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    incidence = np.eye(len(xyz))[i] - np.eye(len(xyz))[j]
    edges = (incidence[:, :, None] * directions[:, None, :]).reshape(len(i), -1)
    matrix = edges.T @ edges
    load = fp.mb.load_vector(xyz, domains).ravel()
    result, motion = fp.response(matrix, xyz, domains)
    reference = np.linalg.pinv(matrix) @ load
    np.testing.assert_allclose(motion, reference, atol=1e-10)
    assert result["variance"] == pytest.approx(load @ reference)
    patch = edges[:4]
    increment = 3 * patch.T @ patch
    slope = fp.sensitivity({"R": motion}, increment, 12)["R"]
    assert slope == pytest.approx(np.mean((patch @ reference) ** 2))
    actual = result["variance"] - load @ np.linalg.pinv(matrix + increment) @ load
    assert 0 < actual <= 12 * slope


def test_location_matching_excludes_site_and_resolves_ties():
    distances = np.abs(np.arange(7)[:, None] - np.arange(7))
    pool = fp.candidates(distances, np.arange(7), np.array([2, 3]))
    assert len(pool) == len(set(map(tuple, pool)))
    assert not np.isin(pool, [2, 3]).any()
    assert [1, 4] in pool.tolist()
    assert fp.connected(distances <= 1)
    assert not fp.connected(distances == 0)
    assert not len(fp.candidates(distances, [2, 3, 4], [2, 3]))
    target = np.array([50, 30, 40, 10, 18, 23, 15, 15, 9, 1])
    patches = [[1, 2, 3, 6], [1, 2, 3, 4], [3, 4, 5, 7]]
    matches = [dict(residues=p, values=target.tolist()) for p in patches]
    assert fp.select(matches, target) == patches[1:]
    assert fp.select(matches[::-1], target) == patches[1:]
    assert fp.select([], target) == []


def test_saved_comparisons_keep_all_occupancies_and_distinguish_modes(
    saved, monkeypatch
):
    monkeypatch.setattr(
        fp, "network", lambda *_: pytest.fail("Unexpected new calculation")
    )
    assert fp.verify(saved) == dict(eligible=52, retained=7, comparisons=6)
    for run in saved["results"]:
        for row in run["comparisons"]:
            assert 0 < row["budgets"]["relaxed"] < row["budgets"]["nominal"]
            for key in fp.BASES:
                primary = row["patches"]["atomic"]["relaxed"]["effects"][key]
                assert (
                    0
                    < primary["reduction_percent"]
                    < row["effects"][key]["reduction_percent"]
                )
                controls = [
                    p["relaxed"]["effects"][key]["reduction_percent"]
                    for name, p in row["patches"].items()
                    if name.startswith("control_")
                ]
                assert sum(x > primary["reduction_percent"] for x in controls) >= 6
        for key in fp.BASES:
            before = run["baseline"][key]
            after = run["comparisons"][1]["mobile"][key]
            assert before["variance"] > after["variance"]
            assert before["softest"]["contribution"] < after["softest"]["contribution"]
            assert (
                before["softest"]["span_angstrom"] < after["softest"]["span_angstrom"]
            )
    items = {x["id"] for x in saved["attribution"]["items"]}
    assert {
        "doi:10.1038/nsmb.2002",
        "doi:10.1006/jmbi.2001.4695",
        "doi:10.1063/1.3013558",
        "doi:10.1016/0022-2836(73)90011-9",
        "doi:10.1016/S0006-3495(01)76033-X",
    } <= items
    assert any(x.startswith("ref:allomt:partner_mechanics:") for x in items)


@pytest.mark.parametrize(
    "field",
    [
        "shared",
        "eligible",
        "selected",
        "budget",
        "weight",
        "span",
        "slope",
        "effect",
        "edges",
        "mobile",
    ],
)
def test_reject_changed_controls(saved, field):
    matching = saved["matching"]
    row = saved["results"][0]["comparisons"][1]
    case = row["patches"]["atomic"]
    if field == "shared":
        matching["maltose"].remove(330)
    elif field == "eligible":
        matching["eligible"][0]["values"][0] = 0
    elif field == "selected":
        matching["selected"].reverse()
    elif field == "budget":
        case["relaxed"]["half_trace"] = case["nominal"]["half_trace"]
    elif field == "weight":
        row["weight"] = 0.5
    elif field == "span":
        row["mobile"]["RS"]["softest"]["span_angstrom"] += 0.001
    elif field == "slope":
        row["sensitivity"]["R"] = 0
    elif field == "effect":
        case["nominal"]["effects"]["R"]["change"] *= -1
    elif field == "edges":
        case["interdomain_edges"] += 1
    elif field == "mobile":
        row["mobile"]["R"]["variance"] *= 1.1
    with pytest.raises(ValueError):
        fp.verify(saved)
