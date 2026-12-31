"""Offline regression of the fixed-coordinate comparison and its sampled views."""

import json
from pathlib import Path

import numpy as np
import pytest

from devtools import mbp_observations as obs
from devtools import mbp_partner as mb


@pytest.fixture
def saved():
    path = (
        Path(__file__).resolve().parents[2] / "devguide/validation/2026-12-26-mbp.json"
    )
    return json.loads(path.read_text())


def test_mbp_replay_with_two_probes_and_two_directions(saved, monkeypatch):
    monkeypatch.setattr(obs, "detect", lambda *_: pytest.fail("Unexpected DFND solve"))
    monkeypatch.setattr(obs, "relax", lambda *_: pytest.fail("Unexpected relaxation"))
    replay = obs.verify(saved)
    for key in mb.CONDITIONS:
        assert replay[key]["converged"] == 2
        for probe in ("1.4", "1.0"):
            assert replay[key]["local_counts"][probe] == dict(
                open=2, closed=0, unknown=0
            )
    for run in saved["mechanics"]:
        assert run["binder_without_sugar"] < run["binder_with_sugar"] < 0
        assert run["raw_cycle"] > 0
        assert run["predicted_cycle"] == pytest.approx(run["raw_cycle"], abs=1e-12)
    geometry = saved["geometry"]
    assert geometry["whole_protein_connectivity"] == "unknown"
    assert (
        max(x["lining_atoms"] for x in geometry["uncut_reference"]["R"]["1.4"]) > 1000
    )
    items = {
        entry["id"]
        for part in (saved, geometry)
        for entry in part["attribution"]["items"]
    }
    assert {
        "doi:10.1038/nsmb.2002",
        "doi:10.1006/jmbi.2001.4695",
        "doi:10.1063/1.3013558",
        "doi:10.1007/BF01589116",
        "doi:10.1016/0022-2836(73)90011-9",
    } <= items
    assert any(key.startswith("topomt:software:") for key in items)
    assert "doi:10.1093/bioinformatics/btab496" not in items


def test_mbp_rejects_nonadditive_record(saved):
    saved["mechanics"][0]["additive_variance"] += 0.01
    with pytest.raises(ValueError, match="cycle"):
        obs.verify(saved)


@pytest.mark.parametrize(
    "field", ["contacts", "convergence", "lineage", "access", "occupation"]
)
def test_mbp_rejects_inconsistent_assays(saved, field):
    run = saved["geometry"]["conditions"]["RSF"]
    row = run["structures"][1]
    if field == "contacts":
        row["proposal"]["contacts"]["F"]["retained"] += 1
    elif field == "convergence":
        row["minimization"]["force_rms_kj_mol_nm"] = 1
    elif field == "lineage":
        run["proposals"][0]["structure_index"] = 2
    elif field == "access":
        run["local_access"]["relaxed"]["1.4"]["counts"]["closed"] = 1
    else:
        del row["relaxed"]["sasa_angstrom2"]["RF"]
    with pytest.raises(ValueError):
        obs.verify(saved)


def test_unconfirmed_relaxation_or_split_cannot_create_transition(saved):
    run = saved["geometry"]["conditions"]["R"]
    rows = run["structures"]
    rows[1]["minimization"]["converged"] = None
    hits = rows[2]["relaxed"]["local_dfnd"]["1.4"]["matches"]
    hits.append(dict(hits[0], b="alternative"))
    summary = obs.summaries(rows, "relaxed", run["parents"])["1.4"]
    assert summary["counts"] == dict(open=1, closed=0, unknown=1)
    assert summary["open_fraction_bounds"] == [0.5, 1]
    assert [edge["event"] for edge in summary["transitions"]] == ["unknown", "unknown"]


def test_centre_projection_is_rigid_invariant_and_rejects_extra_nulls():
    xyz = np.random.default_rng(183).normal(size=(9, 3))
    domains = [np.arange(4), np.arange(4, 9)]

    def solve(x, groups):
        i, j = np.triu_indices(len(x), 1)
        directions = x[i] - x[j]
        directions /= np.linalg.norm(directions, axis=1)[:, None]
        incidence = np.eye(len(x))[i] - np.eye(len(x))[j]
        constraints = (incidence[:, :, None] * directions[:, None, :]).reshape(
            len(i), -1
        )
        load = mb.load_vector(x, groups)
        return mb.variance(constraints.T @ constraints, x, load)

    expected = solve(xyz, domains)
    q, _ = np.linalg.qr(np.random.default_rng(51).normal(size=(3, 3)))
    order = np.arange(len(xyz))[::-1]
    moved = (xyz @ q + [5, -3, 2])[order]
    assert solve(moved, [order[g] for g in domains]) == pytest.approx(
        expected, abs=1e-12
    )
    with pytest.raises(ValueError, match="six rigid modes"):
        mb.variance(np.zeros((27, 27)), xyz, mb.load_vector(xyz, domains))
