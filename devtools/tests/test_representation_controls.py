"""Offline checks of the paired ligand, site and PDZ3 receipts."""

import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[2] / "devguide/validation"


def _receipt(stem):
    return json.loads((ROOT / f"2026-12-31-{stem}.json").read_text())


def test_frozen_input_is_checked_before_conversion(tmp_path):
    from devtools.representation_inputs import read_structure

    (tmp_path / "3UUO.pdb").write_bytes(b"modified")
    with pytest.raises(ValueError, match="Changed deposited input"):
        read_structure(tmp_path, "3UUO")


def test_within_crystal_scale_transfer_and_ranked_spectra():
    from devtools.representation_inputs import HASHES

    result = _receipt("3uuo")
    assert result["sha256"] == HASHES["3UUO"]
    ids = {item["id"] for item in result["attribution"]["items"]}
    assert {
        "doi:10.1021/acs.jpcb.7b10325",
        "doi:10.1021/acs.jcim.2c00138",
        "doi:10.2210/pdb3UUO/pdb",
    } <= ids
    a, b = result["chains"]["A"], result["chains"]["B"]
    assert a["ligand_nodes"] == b["ligand_nodes"] == 23
    for law in ("uniform", "atomic_distance"):
        for state in ("deleted", "retained"):
            for obs in ("node", "group_heavy_mean"):
                fit = a["models"][law][state][obs]
                transfer = b["models"][law][state][obs]
                assert (fit["sites"], transfer["sites"]) == (305, 315)
                assert transfer["scale_source_digest"] == fit["digest"]
                assert (
                    transfer["transferred_scale_angstrom2"]
                    == fit["local_scale_angstrom2"]
                )
                assert (
                    transfer["transferred_rmse_angstrom2"]
                    >= transfer["local_rmse_angstrom2"]
                )
        for chain in (a, b):
            f = chain["models"][law]["frequencies"]
            u = np.array(f["eigenvalues_with_partner"])
            v = np.array(f["eigenvalues_without_partner"])
            assert len(u) == len(v) == 10
            np.testing.assert_allclose(
                f["log_frequency_ratios"], np.log(np.sqrt(u / v))
            )
            assert 0 < f["subspace_overlap"] <= 1
            assert sum(
                r["curvature"] for r in f["spring_blocks"].values()
            ) == pytest.approx(sum(u))


def test_benzene_retention_is_a_point_control():
    import elastnetmt as enm
    from devtools.representation_inputs import HASHES

    result = _receipt("benzene-occupancy")
    for code in ("181L", "1L83"):
        system = result["systems"][code]
        assert system["sha256"] == HASHES[code]
        assert len(system["truth"]["lining"]) == 12
        for state, fits in (("deleted", True), ("retained", False)):
            row = system["conditions"][state]
            evidence = enm.evaluate_pocket_localization(
                row["evaluated"],
                center_margin=f"{row['center_margin_angstrom']} angstrom",
            )
            assert evidence["probe_fits_center"] is row["probe_fits_center"] is fits
            assert evidence["first_rank"] == row["first_rank"] == (2 if fits else None)
            assert evidence["access_state"] == row["access_state"] == "unknown"


def test_native_templates_match_receptor_only_and_preserve_edit_direction():
    observed = _receipt("pdz3-native-templates")
    assert set(observed) == {"4.5", "5"}
    for cutoff, run in observed.items():
        assert run["contact_cutoff_angstrom"] == float(cutoff)
        first, second = (run["templates"][code] for code in ("5HF1", "5HEY"))
        assert (first["peptide"], second["peptide"]) == ("PHE7", "THR7")
        assert first["receptor_ca"] == second["receptor_ca"]
        assert len(first["receptor_ca"]) == 117
        for template in (first, second):
            for prep in template["preparations"].values():
                assert not prep["unassessed"]
                if prep["generated"]:
                    screen = prep["steric_screen"]
                    assert screen["n_overlaps"] == screen["n_pairs_unassessed"] == 0
            for law in ("binary", "count"):
                changes = template["changes"][law]
                assert len(changes) == 4
                for name, row in changes.items():
                    assert row["C_minus_B"] == pytest.approx(row["C"] - row["B"])
                    if law == "count":
                        sign = -1 if name.startswith("330") else 1
                        assert sign * row["B"] > sign * row["C"] > run["tolerance"]
        assert second["changes"]["binary"]["330_on_reference"]["B"] == pytest.approx(0)


def test_profile_replay_checks_sites_scales_and_transfer_errors():
    import gzip
    from hashlib import sha256

    from devtools.ligand_b_factors import common_site_errors

    result = _receipt("3uuo")
    payload = gzip.decompress((ROOT / "2026-12-31-3uuo-profiles.json.gz").read_bytes())
    assert sha256(payload).hexdigest() == result["uncompressed_profile_sha256"]
    profiles = json.loads(payload)
    for chain, profile in profiles.items():
        models = result["chains"][chain]["models"]
        for key, raw in profile["fluctuations"].items():
            law, state = key.split("/")
            for obs, data in profile["observed"].items():
                row = models[law][state][obs]
                values = data["angstrom2"]
                assert sum(data["counts"]) == row["atoms"]
                assert len(raw) == len(values) == row["sites"]
                assert row["pearson"] == pytest.approx(np.corrcoef(raw, values)[0, 1])
                assert row["local_scale_angstrom2"] == pytest.approx(
                    np.dot(raw, values) / np.dot(raw, raw)
                )
    restricted = common_site_errors(profiles, result["chains"])
    assert restricted["sites"] == result["exploratory_common_sites"]["sites"]
    for key, row in restricted["rmse_angstrom2"].items():
        assert row == pytest.approx(
            result["exploratory_common_sites"]["rmse_angstrom2"][key]
        )
    profiles["B"]["residues"][1] = profiles["B"]["residues"][0]
    with pytest.raises(ValueError, match="Ambiguous"):
        common_site_errors(profiles, result["chains"])
