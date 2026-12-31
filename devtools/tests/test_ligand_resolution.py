"""Check the matched ligand controls independently of the original coordinates."""

import json

import numpy as np
import pytest

from devtools import ligand_resolution as study


@pytest.fixture
def saved():
    path = study.bridge.PRIOR.with_name("2026-12-27-ligand-resolution.json")
    return json.loads(path.read_text())


@pytest.mark.parametrize("scale", [0.37, 1.0, 3.4])
def test_recover_cross_weight_with_unchanged_internal_springs(scale):
    # Seven receptor sites and three mobile sites. Build both Hessians
    # directly from extension vectors, independently of the trace search.
    n = 7
    xyz = np.random.default_rng(34).normal(size=(10, 3))
    i, j = np.triu_indices(len(xyz), 1)
    d = xyz[i] - xyz[j]
    d /= np.linalg.norm(d, axis=1)[:, None]
    incidence = np.eye(len(xyz))[i] - np.eye(len(xyz))[j]
    rows = (incidence[:, :, None] * d[:, None, :]).reshape(len(i), -1)
    w = np.where((i < n) & (j >= n), scale, 1.0)
    h = (rows.T * w) @ rows
    r = 3 * n
    relaxed = h[:r, :r] - h[:r, r:] @ np.linalg.solve(h[r:, r:], h[r:, :r])
    target = np.trace(relaxed) / 2 - n * (n - 1) / 2
    assert study.interface_scale(rows.T @ rows, n, target) == pytest.approx(
        scale, abs=1e-9, rel=0
    )


def test_nontransmitting_partner_cannot_match_positive_stiffness():
    eye = np.eye(3)
    h = np.block([[eye, -eye], [-eye, eye]])
    with pytest.raises(ValueError, match="outside"):
        study.interface_scale(h, 1, 1.0)
    for target in (0, -1, np.nan, np.inf):
        with pytest.raises(ValueError, match="Positive target"):
            study.interface_scale(h, 1, target)


def test_replay_with_other_units_and_no_calculation(saved, monkeypatch):
    monkeypatch.setattr(study.ds, "prepare", lambda *_: pytest.fail("New inputs"))
    monkeypatch.setattr(study.study, "project", lambda *_: pytest.fail("New solve"))
    with study.ds.puw.context(standard_units=["pm", "ps", "kJ/mol"]):
        study.verify(json.loads(json.dumps(saved, sort_keys=True)))
    credits = saved["attribution"]
    ids = {x["id"] for x in credits["items"]}
    assert ids == {x["item_id"] for x in credits["uses"]}
    assert {
        "doi:10.1016/S0006-3495(01)76033-X",
        "doi:10.1063/1.3013558",
        "doi:10.1016/0022-2836(92)90582-5",
        "doi:10.1016/S0969-2126(97)00253-0",
    } <= ids
    for key in ("partner_mechanics", "mbp_maltose"):
        assert any(i.startswith(f"ref:allomt:{key}:") for i in ids)


def test_signed_effect_and_per_load_discrepancy(saved):
    results = study.summarize(saved)
    assert set(results) == {"1ANF.RS", "1AKE.RS", "1AKE.RB"}
    assert results["1ANF.RS"]["coupling_percent"]["heavy.unit"] == pytest.approx(
        -13.75320446
    )
    assert results["1ANF.RS"]["gap_points"]["carbon.relaxed"] == pytest.approx(
        0.5017015
    )
    assert results["1AKE.RS"]["gap_points"]["carbon.relaxed"] == pytest.approx(
        15.090926
    )
    assert results["1AKE.RB"]["gap_points"][
        "carbon_phosphorus.relaxed"
    ] == pytest.approx(4.90644)
    wall = study.summarize(saved, reporter="wall")
    assert set(wall) == {"1ANF.RS"}
    assert wall["1ANF.RS"]["gap_points"]["carbon.relaxed"] == pytest.approx(
        0.051329, abs=1e-6
    )
    for law in study.LAWS:
        for entry in study.summarize(saved, law).values():
            gaps = entry["gap_points"]
            assert gaps["carbon.relaxed"] < gaps["carbon.nominal"]
            assert gaps["footprint.relaxed"] > gaps["footprint.nominal"]


def test_matched_node_count_retains_distinct_atom_maps(saved):
    for pose in saved["results"]["1AKE"]["poses"].values():
        options = pose["options"]
        carbon = set(options["carbon"]["atoms"])
        assert len(carbon) == 20
        other = [set(options[k]["atoms"]) - carbon for k in study.AP5_CONTROLS]
        assert len(other) == 4 and all(len(x) == 5 for x in other)
        assert len(set.union(*other)) == 20


def test_site_choices_at_equal_count_and_trace(saved):
    for law in study.LAWS:
        rows = study.summarize(saved, law=law, matching="relaxed")
        for key in ("1AKE.RS", "1AKE.RB"):
            gaps = rows[key]["gap_points"]
            assert set(gaps) == {
                "heavy.unit",
                "carbon.relaxed",
                "footprint.relaxed",
                *(f"{k}.relaxed" for k in study.AP5_CONTROLS),
            }
            assert max(
                gaps["carbon_phosphorus.relaxed"], gaps["carbon_oxygen.relaxed"]
            ) < min(
                gaps["carbon_nitrogen_a.relaxed"], gaps["carbon_nitrogen_b.relaxed"]
            )
            # The ordering within the phosphate chain depends on the pose.
            assert (
                gaps["carbon_phosphorus.relaxed"] < gaps["carbon_oxygen.relaxed"]
            ) == (key == "1AKE.RS")


def test_unit_mbp_reproduces_the_original_observed_axis(saved):
    prior = json.loads(study.ds.contacts.PRIOR.read_text())
    case = saved["results"]["1ANF"]
    run = prior["results"]["observed"]["1ANF"]["runs"][0]
    options = case["poses"]["RS"]["options"]
    assert options["footprint"]["residues"] == prior["inputs"]["1ANF"]["sugar_wall"]
    assert options["carbon"]["atoms"] == prior["inputs"]["1ANF"]["node_atoms"]["C"]
    for key, states in (
        ("R", case["receptor"]),
        ("RS", options["heavy"]["rows"]["unit"]["states"]),
    ):
        for reporter, value in run["variance"][key].items():
            assert states["unit12"]["variance"][reporter] == pytest.approx(
                value, abs=1e-10, rel=0
            )


@pytest.mark.parametrize(
    ("defect", "message"),
    [
        ("source", "Changed inputs"),
        ("omitted", "Incomplete representation"),
        ("sites", "ligand map"),
        ("weight", "Stiffness target"),
        ("budget", "spring weights"),
        ("intact", "Intact complex"),
        ("singular", "Unresolved modes"),
        ("pose", "ligand pose"),
        ("reference", "reference projection"),
        ("alternate", "Unchanged AP5"),
    ],
)
def test_corrupt_comparison_is_rejected(saved, defect, message):
    positions = saved["results"]["1AKE"]["poses"]
    options = positions["RS"]["options"]
    entry = options["carbon"]["rows"]["relaxed"]
    state = entry["states"]["unit12"]
    if defect == "source":
        saved["distant_sha256"] = ""
    elif defect == "omitted":
        options.pop("carbon_oxygen")
    elif defect == "sites":
        options["carbon_nitrogen_b"]["atoms"] = options["carbon_phosphorus"]["atoms"]
    elif defect == "weight":
        entry["relaxed"] -= 1
    elif defect == "budget":
        entry["nominal"] += 1
    elif defect == "intact":
        state["intact"]["domains"] *= 0.9
    elif defect == "singular":
        state["nullity"] = 7
    elif defect == "pose":
        positions.pop("RB")
    elif defect == "reference":
        saved["results"]["1OMP"]["receptor"]["inverse_all"]["variance"]["wall"] *= 2
    elif defect == "alternate":
        changed = options["carbon"]["rows"]["unit"]["states"]["unit12"]
        for field in ("variance", "intact"):
            changed[field]["lid_core"] *= 0.98
    with pytest.raises(ValueError, match=message):
        study.verify(saved)
