"""Exercise fixed geometry, axis matching and the saved MBP comparison."""

import json
from pathlib import Path

import molsysmt as msm
import numpy as np
import pytest

from devtools import mbp_contacts as contacts
from devtools import mbp_geometry as study
from elastnetmt import pyunitwizard as puw


@pytest.fixture
def saved():
    name = "devguide/validation/2026-12-26-mbp-geometry.json"
    return json.loads((Path(__file__).resolve().parents[2] / name).read_text())


def test_geometry_replay_without_coordinates(saved, monkeypatch):
    monkeypatch.setattr(study, "prepare", lambda *_: pytest.fail("New preparation"))
    monkeypatch.setattr(study, "solve", lambda *_: pytest.fail("New spectrum"))
    assert study.verify(saved) == dict(
        common_positions=357, cutoffs_angstrom=[12, 14], contrasts=8
    )
    assert 367 not in saved["common_positions"]
    for entry in saved["results"]["common"].values():
        assert [len(g) for g in entry["anchors"]["domains"]] == [155, 187]
        assert [len(g) for g in entry["anchors"]["wall"]] == [7, 7]
        for row in entry["runs"]:
            assert len(row["patches"]) == 8
    for row in saved["contrasts"]:
        for name in ("maltose", "maltose_3pgf", "antibody"):
            effect = row[name]
            assert effect["combined"] == pytest.approx(
                effect["geometry"] + effect["coupling"], abs=1e-12
            )
            assert effect["coupling"] < 0
    items = {v["id"] for v in saved["attribution"]["items"]}
    assert {
        "doi:10.1021/bi00159a003",
        "doi:10.1016/S0969-2126(97)00253-0",
        "doi:10.1038/nsmb.2002",
        "doi:10.1006/jmbi.2001.4695",
        "doi:10.1063/1.3013558",
        "doi:10.1016/S0006-3495(01)76033-X",
    } <= items
    for ref in ("partner_mechanics", "mbp_maltose"):
        assert any(item.startswith(f"ref:allomt:{ref}:") for item in items)


def test_anchor_forces_and_graph_intersection_on_sparse_source_axis():
    xyz = np.random.default_rng(147).uniform(0, 4, size=(16, 3))
    system = msm.native.MolSys(n_atoms=len(xyz))
    system.structures = msm.native.Structures(
        coordinates=puw.quantity(xyz[None], "angstrom")
    )
    ca = np.arange(1, 16, 2)
    source = study.Entry("fixture", system, dict(R=ca), np.arange(8), [], [])
    graph = ~np.eye(8, dtype=bool)
    graph[1, 6] = graph[6, 1] = False
    load = study.mb.load_vector(xyz[ca], (np.arange(4), np.arange(4, 8)))
    loads = {"domains": load}
    result = study.frozen_graph(source, ca, 12, graph, loads)
    i, j = np.where(np.triu(graph, 1))
    directions = xyz[ca[i]] - xyz[ca[j]]
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    incidence = np.eye(8)[i] - np.eye(8)[j]
    edges = (incidence[:, :, None] * directions[:, None, :]).reshape(len(i), -1)
    expected = load.ravel() @ np.linalg.pinv(edges.T @ edges) @ load.ravel()
    assert result["domains"] == pytest.approx(expected, abs=1e-11)
    graph[0, 2:] = graph[2:, 0] = False
    assert study.frozen_graph(source, ca, 12, graph, loads) is None


def test_signed_contrast_keeps_baselines():
    result = study.contrast(4, 2, 1)
    assert result == dict(
        geometry=-2,
        coupling=-1,
        combined=-3,
        geometry_percent=-50,
        coupling_percent=-50,
        combined_percent=-75,
    )


def test_mbp_sources_checked_before_loading(tmp_path):
    path = tmp_path / "1OMP.pdb"
    path.write_bytes(b"other structure")
    with pytest.raises(ValueError, match="1OMP"):
        study.prepare("1OMP", path)
    with pytest.raises(ValueError, match="Missing positions"):
        study.mapped_indices(np.array([1, 2, 4, 5]), [2, 3])


def test_common_positions_serializable_from_molecular_integer_axes(tmp_path):
    first = dict.fromkeys(np.arange(1, 371, dtype=np.int64), "ALA")
    first[367] = "ARG"
    third = {i: r for i, r in first.items() if i <= 165 or 175 <= i <= 367}
    third[367] = "ASN"
    mapped = study.matching({"1OMP": first, "1ANF": first.copy(), "3PGF": third})
    target = tmp_path / "axis.json"
    target.write_text(json.dumps(mapped))
    assert json.loads(target.read_text()) == [*range(1, 166), *range(175, 367)]


def test_edge_partition_keeps_unassigned_positions_separate():
    native = ~np.eye(5, dtype=bool)
    shared = np.zeros_like(native)
    shared[0, 2] = shared[2, 0] = True
    domains = [np.arange(2), np.arange(2, 4)]
    bridges, other = contacts.split(native, shared, domains)
    assert np.triu(bridges, 1).sum() == 3
    assert not bridges[4].any()
    assert other[4].sum() == 4
    assert not (other & bridges).any()
    assert not ((other | bridges) & shared).any()
    np.testing.assert_array_equal(other | bridges | shared, native)
    with pytest.raises(ValueError, match="outside native"):
        contacts.split(shared, native, domains)


def test_restoring_interdomain_contacts_recovers_native_order():
    saved = json.loads(
        contacts.PRIOR.with_name("2026-12-26-mbp-contacts.json").read_text()
    )
    assert contacts.verify(saved) == {"comparisons": 4, "networks": 40}
    for run in saved["runs"]:
        models = run["conditions"]
        for code in set(models) - {"1OMP"}:
            for key in study.REPORTERS:
                for state in ("native", "bridges", "shared", "other"):
                    free = models["1OMP"][state]["variance"][key]
                    bound = models[code][state]["variance"][key]
                    if state in ("native", "bridges"):
                        assert bound < free
                    else:
                        assert bound > free
    row = saved["runs"][0]["conditions"]["3PGF"]
    row["other"]["edges"] += 1
    with pytest.raises(ValueError, match="edge partition"):
        contacts.verify(saved)
    row["other"]["edges"] -= 1
    row["bridges"]["variance"]["wall"] *= 5
    with pytest.raises(ValueError, match="increased"):
        contacts.verify(saved)


@pytest.mark.parametrize(
    "field",
    [
        "sequence",
        "sugar",
        "axis",
        "anchor",
        "pose",
        "site",
        "budget",
        "variance",
        "shared",
        "coupling",
        "control",
    ],
)
def test_invalid_mbp_record(saved, field):
    model = saved["results"]["common"]["1ANF"]
    row = model["runs"][0]
    if field == "sequence":
        saved["inputs"]["3PGF"]["names"][-1] = "ARG"
    elif field == "sugar":
        saved["inputs"]["1ANF"]["node_atoms"]["C"][0] = 0
    elif field == "axis":
        saved["common_positions"].append(367)
    elif field == "anchor":
        model["anchors"]["wall"][0][0] += 1
    elif field == "pose":
        saved["results"]["common"]["1OMP"]["runs"][0]["variance"]["RS"] = row[
            "variance"
        ]["RS"]
    elif field == "site":
        saved["inputs"]["1ANF"]["sugar_wall"].remove(344)
    elif field == "budget":
        row["added_weight"] += 1
    elif field == "variance":
        row["variance"]["RS"]["wall"] = 2 * row["variance"]["R"]["wall"]
    elif field == "shared":
        row["shared_graph"]["edges"] -= 1
    elif field == "coupling":
        saved["contrasts"][0]["maltose"]["coupling"] *= -1
    elif field == "control":
        del row["patches"]["control_3"]
    with pytest.raises(ValueError):
        study.verify(saved)


def test_mobility_controls_are_eligible_in_both_receptors():
    record = json.loads(
        study.FOOTPRINT.with_name("2026-12-31-mbp-mobility.json").read_text()
    )
    assert record["sha256"] == {k: study.SOURCES[k] for k in ("1OMP", "1ANF")}
    assert (record["receptor_count"], record["partner_count"]) == (370, 23)
    for name, counts in (("GNM", [22, 14]), ("ANM", [9, 2])):
        panel = record["panels"][name]
        assert panel["maximum_internal_delta"] < 0
        for i, reporter in enumerate(panel["reporters"]):
            pools = []
            for code in ("1OMP", "1ANF"):
                row = panel["matched"][code][i]
                assert row["residue"] == reporter["residue"] == study.PROBE_RESIDUES[i]
                pools.append({m["residue"] for m in row["controls"]})
                assert pools[-1].isdisjoint([*record["wall"], *study.PROBE_RESIDUES])
                for m in row["controls"]:
                    assert abs(m["distance_nm"] - row["distance_nm"]) <= 0.2 + 1e-12
                    assert abs(m["degree"] - row["degree"]) <= 1
            common = reporter["common_controls"]
            assert len(common) == counts[i]
            assert [r["residue"] for r in common] == sorted(pools[0] & pools[1])
            for r in [reporter["profile"], *common]:
                assert r["delta"] == pytest.approx(
                    r["internal_delta"]
                    + r.get("rotation_contribution", 0)
                    + r["translation_cross_delta"]
                    + panel["translation_variance_delta"]
                )
