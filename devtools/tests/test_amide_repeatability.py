"""Mechanical, structural and offline controls for the NH-R2 diagnostic."""

import csv
import json

import numpy as np
import pytest
from pyunitwizard.record import RecordError

from devtools import amide_order as nh
from devtools import amide_repeatability as repeat
from devtools import amide_repeatability_score as score

ROOT = repeat.PRED.with_name("2026-12-27-amide-repeatability")


@pytest.fixture
def record():
    return json.loads(ROOT.with_suffix(".json").read_text())


def test_rank_boundaries_do_not_split_ties():
    eig = np.arange(1.0, 21)
    eig[2] = eig[1] + 1e-12
    eig[10:12] = eig[9]
    assert repeat.boundaries(eig) == [0, 3, 12, 20]
    with pytest.raises(ValueError, match="Unresolved"):
        repeat.boundaries(np.ones(12))
    for invalid in [[0, 1, 2], [2, 1, 3], [1, 2, np.nan]]:
        with pytest.raises(ValueError, match="spectrum"):
            repeat.boundaries(np.array(invalid))


def test_spectral_partition_against_known_subspaces():
    rng = np.random.default_rng(456)
    basis, _ = np.linalg.qr(rng.normal(size=(12, 12)))
    internal = basis[:, 6:]
    eig = np.array([1, 1, 2, 3, 4, 5])
    operator = (internal * eig) @ internal.T
    cov = (internal / eig) @ internal.T
    jac = rng.normal(size=(2, 3, 9))
    rec = nh.Receptor(None, None, None, np.array([1, 2]), jac, None, None, {})
    parts = repeat.split(rec, operator, cov)
    assert parts["cuts"] == [0, 2, 3, 6]
    for i, block in enumerate([slice(2), slice(2, 3), slice(3, 6)]):
        v = internal[:, block]
        sub = (v / eig[block]) @ v.T
        np.testing.assert_allclose(parts["angular"][i], rec.amplitudes(sub))
        assert parts["trace"][i] == pytest.approx(np.trace(sub))
    with pytest.raises(AssertionError):
        repeat.split(rec, operator, 2 * cov)


def test_grid_keeps_each_contrast_and_sign():
    free = {"a": np.array([0.5, 0.8]), "b": np.array([0.7, 0.6])}
    bound = {
        "c": (np.array([0.5, 0.6]), np.array([0.6, 0.7])),
        "d": (np.array([0.9, 0.5]), np.array([0.8, 0.6])),
    }
    grid = score.measure_grid(free, bound, np.array([0.1, -0.4]))
    assert grid["mean_range"] == pytest.approx(0.35)
    assert grid["larger_range"] == 1
    assert grid["cells"]["a/c"]["heavy"]["mae"] == pytest.approx(0.15)
    assert grid["cells"]["b/d"]["geometry"]["bias"] == pytest.approx(0.2)
    assert grid["cells"]["a/d"]["negative_increments"] == 1
    assert grid["cells"]["b/d"]["negative_increments"] == 1
    assert grid["cells"]["a/c"]["negative_increments"] == 0


def test_free_profile_reports_ties_and_constant_ranks():
    x = np.array([0.1, 0.2, 0.2, 0.4])
    assert score.free_profile(x, -x)["spearman"] == pytest.approx(-1)
    assert score.free_profile(np.ones(4), x)["spearman"] is None
    assert score.free_profile(x, np.ones(4))["spearman"] is None


def test_offline_replay_preserves_original_observations(record, monkeypatch):
    monkeypatch.setattr(nh.msm, "convert", lambda *a, **kw: pytest.fail("new model"))
    with nh.enm.pyunitwizard.context(standard_units=["pm", "ps", "kJ/mol"]):
        stats = score.summarize(record)
        assert score.rmsd_value(
            record["rmsd"]["hbp.bound"]["ca"], "ca"
        ) == pytest.approx(0.59574319)
    expected = json.loads(
        ROOT.with_name(ROOT.name + "-summary.json").read_text(),
        parse_float=lambda value: pytest.approx(float(value), abs=1e-12),
    )
    assert stats == expected
    assert len(record["sources"]) == 11
    for law, run in stats.items():
        for axes in run["fractions"].values():
            for fractions in axes.values():
                for weights in fractions.values():
                    assert sum(weights) == pytest.approx(1)
        families = run["windows"]["full"]["families"]
        assert [(r["paired"], r["free_count"]) for r in families.values()] == [
            (70, 84),
            (122, 140),
            (84, 121),
        ]
        assert [r["larger_range"] for r in families.values()] == (
            [36, 53, 12] if law == "anm12" else [35, 50, 10]
        )
        for family in nh.data.PRIMARY:
            r = families[family]
            assert len(r["cells"]) == 4
            for cell in r["cells"].values():
                assert cell["heavy"]["mae"] > cell["geometry"]["mae"] > r["measured"]
                assert cell["negative_increments"] == 0
            if law == "anm12":
                for free in r["absolute"].values():
                    assert (
                        free["anm"]["mae"]
                        > free["packing"]["mae"]
                        > r["constant"]["mae"]
                    )
                    assert free["anm"]["spearman"] < free["packing"]["spearman"]
        assert families["hbp"]["trim"]["C"]["mean"] < 0.001
        assert families["fkbp"]["copy"]["mean"] < families["fkbp"]["A"]["mean"]
        assert all(
            cell["negative_increments"] > 0
            for family in run["windows"]["low10"]["families"].values()
            for cell in family["cells"].values()
        )


def test_paired_export_independently_recovers_all_errors(record):
    stats = score.summarize(record)
    rows = list(score.paired_rows(record, stats))
    with ROOT.with_suffix(".csv").open() as source:
        for saved, row in zip(csv.DictReader(source), rows, strict=True):
            assert saved.keys() == row.keys()
            for key, value in row.items():
                if isinstance(value, (float, np.floating)):
                    assert float(saved[key]) == pytest.approx(value, abs=1e-12)
                else:
                    assert saved[key] == str(value)
    assert len(rows) == 552
    for law, run in stats.items():
        for name, family in run["windows"]["full"]["families"].items():
            data = [r for r in rows if r["law"] == law and r["family"] == name]
            assert len({r["sequence_position"] for r in data}) == family["paired"]
            width = [r["predicted_max"] - r["predicted_min"] for r in data]
            assert np.mean(width) == pytest.approx(family["mean_range"])
            for i in ("1", "2"):
                for j in ("1", "2"):
                    pair = data[0]["free" + i] + "/" + data[0]["bound" + j]
                    for key, method in (("B", "geometry"), ("C", "heavy")):
                        errors = [
                            abs(
                                r[key + j]
                                - r["A" + i]
                                - r["bound_order"]
                                + r["free_order"]
                            )
                            for r in data
                        ]
                        assert np.mean(errors) == pytest.approx(
                            family["cells"][pair][method]["mae"]
                        )


def test_changed_sources_and_axes_are_refused(record, tmp_path):
    pred = json.loads(repeat.PRED.read_text())
    (tmp_path / "1FKB.cif").write_text("incomplete")
    with pytest.raises(ValueError, match="Changed structure"):
        repeat.prepare(tmp_path, "1FKB.A", pred)
    record["previous"][repeat.RESULT.name] = "missing"
    with pytest.raises(ValueError, match="design"):
        score.verify(record, pred)
    record["previous"][repeat.RESULT.name] = nh.mb.digest(repeat.RESULT)
    record["mapping"]["3G7X.B"]["positions"].pop()
    with pytest.raises(ValueError, match="alignment"):
        score.verify(record, pred)


def test_invalid_mode_partitions_and_positive_coupling(record):
    pred = json.loads(repeat.PRED.read_text())
    row = record["results"]["anm14"]["1FKB.A"]["complex"]
    row["angular"][1][0] = -1.0
    with pytest.raises(ValueError, match="partition"):
        score.verify(record, pred)
    row["angular"][1][0] = 100.0
    with pytest.raises(ValueError, match="coupling"):
        score.verify(record, pred)
    del record["results"]["anm14"]["1FKB.A"]["complex"]
    with pytest.raises(ValueError, match="state"):
        score.verify(record, pred)


def test_displacement_quantity_checks_units_and_sign():
    q = nh.data.quantity(-0.1, "angstrom", "ca_rmsd")
    with pytest.raises(ValueError, match="displacement"):
        score.rmsd_value(q, "ca")
    q = nh.data.quantity(298, "kelvin", "ca_rmsd")
    with pytest.raises(RecordError):
        score.rmsd_value(q, "ca")


def test_structure_and_mode_sources_have_distinct_roles(record):
    attr = record["attribution"]
    mode = next(u for u in attr["uses"] if "prot.20226" in u["item_id"])
    assert mode["context"]["implementation"] == "inspired by"
    mode["roles"] = ["scientific_criterion"]
    with pytest.raises(ValueError, match="comparison source"):
        score.verify_credits(record)
    mode["roles"] = ["scientific_background"]
    ref = next(item for item in attr["items"] if "ja00019a057" in item["id"])
    ref["year"] += 1
    with pytest.raises(ValueError, match="source metadata"):
        score.verify_credits(record)


def test_ackredit_capture_and_detached_reading(record):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("reader") as reader:
        score.summarize(record)
        assert (
            nh.ir.bibliography(record).strip()
            == ROOT.with_suffix(".bib").read_text().strip()
        )
    assert not reader.attribution.to_dict()["uses"]
    with ackredit.capture("outer") as outer, nh.enm.attribution():
        for _ in range(2):
            with ackredit.capture("sources") as captured:
                repeat.credit_sources()
            used = captured.attribution.to_dict()["uses"]
            assert {
                u["context"]["pdb"]
                for u in used
                if "experimental_structures" in u["roles"]
            } == set(repeat.SOURCES)
    keys = [item["id"] for item in outer.attribution.to_dict()["items"]]
    assert len(keys) == len(set(keys))
    assert "doi:10.1002/prot.20226" in keys
