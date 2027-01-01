"""Recalculate the cross-family errors and check the recorded local controls."""

import gzip
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[2] / "devguide/validation"


def _read(name):
    return json.loads((ROOT / f"2026-12-31-{name}.json").read_text())


def test_cross_family_transfer_uses_the_frozen_scales_and_paired_sites():
    from devtools.representation_inputs import HASHES

    panel = _read("ligand-transfer")
    previous = (ROOT / "2026-12-31-3uuo.json").read_bytes()
    assert panel["training_receipt_sha256"] == sha256(previous).hexdigest()
    reference = json.loads(previous)["chains"]["A"]["models"]
    data = gzip.decompress(
        (ROOT / "2026-12-31-ligand-transfer-profiles.json.gz").read_bytes()
    )
    assert sha256(data).hexdigest() == panel["profiles_sha256"]
    profiles = json.loads(data)
    assert panel["training"]["sha256"] == HASHES["3UUO"]
    assert len(panel["scales"]) == 16
    for key, fit in panel["scales"].items():
        law, state, predictor, obs = key.split("/")
        if predictor == "spectral":
            assert fit["scale_angstrom2"] == pytest.approx(
                reference[law][state][obs]["local_scale_angstrom2"], rel=1e-12
            )
    assert "doi:10.1073/pnas.032522499" in {
        i["id"] for i in panel["attribution"]["items"]
    }
    for code, count, ligand_atoms in (
        ("1HCK", 294, 31),
        ("1STP", 121, 16),
        ("3HS4", 257, 13),
    ):
        system, values = panel["systems"][code], profiles[code]
        assert system["sha256"] == HASHES[code]
        assert system["ligand_atoms"] == ligand_atoms
        assert len(set(values["ca_indices"])) == len(values["residues"]) == count
        assert values["raw"].keys() == system["scores"].keys() == panel["scales"].keys()
        errors = {}
        for key, profile in values["raw"].items():
            observed = np.array(values["observed_angstrom2"][key.split("/")[-1]])
            assert observed.shape == (count,)
            scale = panel["scales"][key]
            scores = system["scores"][key]
            assert scores["scale_source_digest"] == scale["digest"]
            predicted = np.array(profile) * scale["scale_angstrom2"]
            errors[key] = predicted - observed
            assert np.sqrt(np.mean(errors[key] ** 2)) == pytest.approx(
                scores["rmse_angstrom2"]
            )
            assert np.mean(errors[key]) == pytest.approx(scores["bias_angstrom2"])
            assert np.corrcoef(predicted, observed)[0, 1] == pytest.approx(
                scores["pearson"]
            )
        assert len(system["contrasts"]) == 16
        for key, row in system["contrasts"].items():
            operation, law, fixed, obs = key.split("/")
            if operation == "add_ligand":
                keys = [f"{law}/{s}/{fixed}/{obs}" for s in ("deleted", "retained")]
            else:
                assert operation == "replace_degree"
                keys = [
                    f"{law}/{fixed}/{p}/{obs}" for p in ("inverse_degree", "spectral")
                ]
                assert (row["delta_rmse_angstrom2"] < 0) == (code == "3HS4")
            a, b = [abs(errors[name]) for name in keys]
            ties = np.isclose(a, b, atol=1e-12, rtol=1e-12)
            assert row["sites"] == count
            assert row["tied"] == ties.sum()
            assert row["improved"] == ((b < a) & ~ties).sum()
            assert row["worsened"] == ((b > a) & ~ties).sum()
            assert row["delta_rmse_angstrom2"] == pytest.approx(
                (np.linalg.norm(b) - np.linalg.norm(a)) / np.sqrt(count)
            )


def test_exchange_labels_and_retain_each_site_derivative_once_per_side():
    dimer = _read("1tcd-stiffness")["cases"]
    fab = _read("3pgf-stiffness")["cases"]
    for cases, edges in ((dimer, 528), (fab, 319)):
        for case in cases.values():
            assert case["status"] == "measured"
            rows = case["rows"]
            assert [r["interface_scale"] for r in rows] == [0.5, 1, 2]
            eigenvalues = np.array([r["eigenvalues_with_partner"] for r in rows])
            assert np.all(np.diff(eigenvalues, axis=0) >= -1e-10)
            for row, values in zip(rows, eigenvalues, strict=True):
                assert row["spring_blocks"]["interface"]["edges"] == edges
                assert 0.5 * np.log(values / case["deletion"]).mean() == pytest.approx(
                    row["mean_log_frequency_ratio"]
                )
                for side in ("partner", "receptor"):
                    assert sum(node["slope"] for node in row[side]) == pytest.approx(
                        row["log_scale_derivative"]
                    )
                    assert len({site["atom_index"] for site in row[side]}) == len(
                        row[side]
                    )
    for a, b in zip(dimer["A"]["rows"], dimer["B"]["rows"], strict=True):
        assert a["partner"] == b["receptor"] and a["receptor"] == b["partner"]
        assert a["eigenvalues_with_partner"] == b["eigenvalues_with_partner"]
    for case in ("RF", "RSF"):
        nominal = fab[case]["rows"][1]
        for side, chain, residue in (("partner", "C", 53), ("receptor", "A", 165)):
            lead = nominal[side][0]
            assert (lead["chain"], int(lead["group"])) == (chain, residue)


def test_fixed_pdz3_controls_survive_only_the_valid_edits():
    cases = _read("pdz3-peptide-edit")["cases"]
    for code, other, count in (("5HF1", "THR", 1), ("5HEY", "PHE", 6)):
        data = cases[code]
        assert data["receptor_ca"] == 117
        ala = data["edits"]["ALA"]
        assert ala["status"] == "measured"
        assert ala["deletion"] == pytest.approx(data["deletion"], abs=1e-12)
        assert ala["backbone"] == pytest.approx(data["backbone"], abs=1e-12)
        assert ala["relative"] - data["native_relative"] == pytest.approx(ala["delta"])
        assert ala["delta"] > 0
        rejected = data["edits"][other]
        assert rejected["status"] == "rejected" and "relative" not in rejected
        for edit, overlaps in ((ala, 0), (rejected, count)):
            screen = edit["report"]["steric_screen"]
            assert screen["overlap_threshold_nm"] == 0.04
            assert screen["n_pairs_unassessed"] == 0
            assert screen["n_overlaps"] == overlaps


def test_atp_static_rank_and_access_are_separate():
    data = _read("atp-access")
    assert (
        data["input"]["sha256"] == _read("ligand-transfer")["systems"]["1HCK"]["sha256"]
    )
    assert data["access_policy"]["connectivity_policy"] == "shared_faces"
    for state, expected in (("deleted", "open"), ("retained", "excluded")):
        view = data["views"][state]
        result, probe = view["localization"], view["probe"]
        assert result["localization"] == "miss"
        assert [item["rank"] for item in view["ranked_rows"]] == [1, 2, 3]
        assert all(
            r["distance_angstrom"] > 5 or r["lining_jaccard"] < 0.3
            for r in view["ranked_rows"]
        )
        assert probe["access"] == expected
        assert (
            result["probe_fits_center"]
            == probe["ray"]["open_witness"]
            == (state == "deleted")
        )
        assert result["access_state"] == ("open" if state == "deleted" else "unknown")
        assert np.linalg.norm(probe["ray"]["direction"]) == pytest.approx(1)
        assert probe["ray"]["margin_angstrom"] == pytest.approx(
            result["center_margin_angstrom"], abs=1e-10
        )


def test_straight_ray_can_fail_even_when_center_fits():
    pytest.importorskip("topomt")
    from devtools.atp_access import PROBE, _witness

    # The first sphere leaves the outward hemisphere open. Six spheres
    # cover every direction but still leave the center clear.
    xyz = 3 * np.vstack((np.eye(3), -np.eye(3)))
    radii = np.full(6, 1.3)
    assert 3 - radii[0] - PROBE > 0
    free = _witness(xyz[:1], radii[:1])
    assert free["open_witness"]
    assert free["margin_angstrom"] == pytest.approx(3 - radii[0] - PROBE)
    enclosed = _witness(xyz, radii)
    assert not enclosed["open_witness"] and enclosed["margin_angstrom"] < 0


def test_hp35_records_each_original_limiting_bond_and_callback_stop():
    data = _read("hp35-motion")
    assert data["converged_by_proposal"] == [False, False]
    report = data["measurements"]
    assert len(report["proposal_coordinates_digest"]) == 64
    assert report["projection_atoms"] == [6, 7]
    assert report["mode_indices"] == [0, 2]
    assert {entry["id"] for entry in data["callback_credit"]["items"]} == {
        "doi:10.1007/BF01589116",
        "software:openmm:" + data["versions"]["openmm"],
    }
    for i, row in enumerate(report["rows"]):
        assert row["draw"]["proposal_index"] == i
        assert row["draw"]["structure_index"] == i + 1
        before = row["proposal"]["limiting_bond"]
        assert before["atom_indices"] != row["final"]["limiting_bond"]["atom_indices"]
        assert abs(before["final_nm"] - before["parent_nm"]) < abs(before["change_nm"])
        for stage in ("proposal", "final"):
            shift = row[stage]["projection"]
            vector = np.array(shift["child_nm"]) - shift["parent_nm"]
            np.testing.assert_allclose(vector, shift["displacement_nm"], atol=1e-14)
            assert np.linalg.norm(vector) == pytest.approx(shift["distance_nm"])
            assert row[stage]["new_close_pairs"] == []
