import json
from hashlib import sha256

import pytest

from devtools import blind_pocket_pilot as pilot
from devtools.pocket_benchmark import evaluate, lining_axis_sha256


def _write(base, filename, value):
    payload = json.dumps(value).encode()
    (base / filename).write_bytes(payload)
    return {"file": filename, "sha256": sha256(payload).hexdigest()}


def _case(base, name, family, role="candidate", apo_access="closed"):
    apo = sha256(name.encode()).hexdigest()
    criteria = dict(
        top=3, centroid_angstrom=5.0, min_lining_jaccard=0.30, probe_angstrom=1.4
    )
    view = "protein-chain"
    site = {"centroid_angstrom": [0, 0, 0], "lining": [["1", "ALA"]]}
    truth = dict(
        **site,
        common_lining_axis=site["lining"],
        apo_sha256=apo,
        source_sha256="a" * 64,
        status="measured",
        reference=name,
    )
    frames = {"static": 1, "single": 4, "mixed": 4}
    pred = dict(
        apo_sha256=apo,
        chain="A",
        criteria=criteria,
        arms={
            arm: dict(candidates=[dict(**site, structure_index=0)], frames=frames[arm])
            for arm in pilot.ARMS
        },
    )
    prediction = _write(base, f"{name}-prediction.json", pred)
    reference = _write(base, f"{name}-reference.json", truth)
    target = dict(
        target=name,
        family=family,
        partition="evaluation",
        role=role,
        apo_sha256=apo,
        chain="A",
        reference=name,
        reference_sha256=reference["sha256"],
    )
    evidence = dict(
        apo_sha256=apo,
        prediction_sha256=prediction["sha256"],
        reference=name,
        reference_source_sha256=truth["source_sha256"],
        chain="A",
        view=view,
        probe_angstrom=1.4,
        lining_axis_sha256=lining_axis_sha256(truth),
        apo={"state": apo_access, "result_key": "apo"},
        observations=[
            dict(
                arm="single",
                rank=1,
                structure_index=0,
                proposal={"state": "closed", "result_key": "single"},
            ),
            dict(
                arm="mixed",
                rank=1,
                structure_index=0,
                proposal={"state": "open", "result_key": "mixed"},
                final={"state": "open", "result_key": "final", "same_site": True},
            ),
        ],
    )
    access = _write(base, f"{name}-access.json", evidence)
    panel = dict(
        schema="elastnetmt.pocket_benchmark@1",
        targets=[target],
        criteria=criteria,
        frames=frames,
        view=view,
    )
    return (
        panel,
        dict(prediction=prediction, reference=reference, access=access),
        evidence,
    )


def test_benchmark_binds_each_stage_and_keeps_known_exposed_controls(tmp_path):
    panel, case, evidence = _case(tmp_path, "A", "one")
    results = evaluate(panel, {"A": case}, tmp_path)
    arm = results["rows"][0]["arms"]
    assert (
        arm["static"]["localization"] == "hit" and arm["static"]["opening"] == "unknown"
    )
    assert arm["single"]["opening"] == "miss"
    assert arm["mixed"]["opening"] == arm["mixed"]["persistent_opening"] == "hit"

    for key, wrong, message in (
        ("probe_angstrom", 1.0, "sealed input"),
        ("lining_axis_sha256", "c" * 64, "mapped site"),
        ("prediction_sha256", "a" * 64, "sealed input"),
    ):
        invalid = evidence | {key: wrong}
        with pytest.raises(ValueError, match=message):
            evaluate(
                panel,
                {"A": case | {"access": _write(tmp_path, "bad.json", invalid)}},
                tmp_path,
            )
    evidence["observations"][-1]["final"]["same_site"] = False
    with pytest.raises(ValueError, match="same mapped site"):
        evaluate(
            panel,
            {"A": case | {"access": _write(tmp_path, "bad.json", evidence)}},
            tmp_path,
        )
    evidence["observations"][-1].pop("final")
    outcome = evaluate(
        panel,
        {"A": case | {"access": _write(tmp_path, "valid.json", evidence)}},
        tmp_path,
    )
    assert outcome["rows"][0]["arms"]["mixed"]["persistent_opening"] == "unknown"

    panel, exposed, _ = _case(
        tmp_path, "B", "two", role="exposed_control", apo_access="open"
    )
    control = evaluate(panel, {"B": exposed}, tmp_path)["rows"][0]["arms"]["mixed"]
    assert control["localization"] == "hit" and control["opening"] == "miss"
    assert control["sites"][0]["proposal_access"] == "open"


def test_benchmark_counts_families_equally_and_keeps_missing_inputs(tmp_path):
    panel, first, _ = _case(tmp_path, "A", "one")
    second, _, _ = _case(tmp_path, "B", "two")
    third, _, _ = _case(tmp_path, "C", "two")
    panel["targets"] += second["targets"] + third["targets"]
    summary = evaluate(panel, {"A": first}, tmp_path)
    group = summary["groups"]["evaluation/candidate"]["opening"]
    assert group["mixed_minus_single"]["bounds"] == [0.0, 1.0]
    assert group["mixed_minus_single"]["paired_difference"] == 1
    assert group["mixed_minus_single"]["paired_coverage"] == 0.5
    assert group["arms"]["mixed"]["missing"] == 2
    assert group["arms"]["mixed"]["hits"] == 1

    panel["targets"][-1]["partition"] = "calibration"
    with pytest.raises(ValueError, match="cannot cross"):
        evaluate(panel, {"A": first}, tmp_path)


def test_benchmark_rejects_replaced_reference_and_sealed_forecast(tmp_path):
    panel, case, _ = _case(tmp_path, "A", "one")
    wrong = case["reference"] | {"sha256": "a" * 64}
    with pytest.raises(ValueError, match="frozen target"):
        evaluate(panel, {"A": case | {"reference": wrong}}, tmp_path)
    forecast = tmp_path / case["prediction"]["file"]
    forecast.write_text(forecast.read_text() + "\n")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        evaluate(panel, {"A": case}, tmp_path)
