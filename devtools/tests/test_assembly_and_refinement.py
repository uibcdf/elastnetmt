"""Check source mappings and recreate the fifth cycle's paired contrasts offline."""

import gzip
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[2] / "devguide/validation"


def _load(name, *, compressed=False):
    path = ROOT / f"2027-01-01-{name}.json"
    if compressed:
        return json.loads(gzip.decompress(path.with_suffix(".json.gz").read_bytes()))
    return json.loads(path.read_bytes())


def test_assembly_context_retains_training_scale_and_shared_experiment():
    data = _load("1stp-assembly", compressed=True)
    mono, tet = (data["profiles"][k] for k in ("monomer", "tetramer"))
    mapping = data["mapping"]
    assert sum(op["identity"] for op in mapping["operations"]) == 1
    assert len(mapping["protein_chains"]) == 4 and mapping["ligand_atoms"] == 64
    assert len(data["residues"]) == 121
    assert mono["observed_angstrom2"] == tet["observed_angstrom2"]
    previous = json.loads((ROOT / "2026-12-31-ligand-transfer.json").read_bytes())
    assert data["cases"]["monomer"]["scores"] == previous["systems"]["1STP"]["scores"]
    assert len(data["assembly_contrasts"]) == 16
    for key, row in data["assembly_contrasts"].items():
        fit = previous["scales"][key]
        a, b = [
            np.array(p["raw"][key]) * fit["scale_angstrom2"]
            - p["observed_angstrom2"][key.split("/")[-1]]
            for p in (mono, tet)
        ]
        base, new = (data["cases"][k]["scores"][key] for k in ("monomer", "tetramer"))
        assert (
            base["scale_source_digest"] == new["scale_source_digest"] == fit["digest"]
        )
        assert row["rmse_change_angstrom2"] == pytest.approx(
            (np.linalg.norm(b) - np.linalg.norm(a)) / np.sqrt(121)
        )
        assert row["improved"] + row["worsened"] + row["tied"] == 121
        for j, (residue, _) in enumerate(data["residues"]):
            if residue in ("116", "117"):
                np.testing.assert_allclose(
                    row["focal_errors_angstrom2"][residue], [a[j], b[j]]
                )


def test_gap_control_tracks_crossing_spring_loss_at_short_cutoff():
    data = _load("fab-gap")["cases"]
    previous = json.loads((ROOT / "2026-12-31-3pgf-stiffness.json").read_bytes())
    for key, view in data.items():
        baseline = previous["cases"][key]["rows"][1]
        assert view["original"]["digest"] == baseline["graph_digest"]
        assert view["original"]["slope"] == pytest.approx(
            baseline["log_scale_derivative"]
        )
        assert all(row["status"] == "measured" for row in view.values())
        assert all(row["sites"]["receptor"]["residue"] == 165 for row in view.values())
        assert view["original"]["sites"]["receptor"]["rank"] == 1
        assert view["short"]["sites"]["receptor"]["slope"] == 0
        assert view["short"]["sites"]["receptor"]["incident_crossings"] == 0
        assert (
            len(view["gap_neighbors"]["omitted_atoms"])
            == len(view["control_neighbors"]["omitted_atoms"])
            == 4
        )
        assert not set(view["gap_neighbors"]["omitted_atoms"]) & set(
            view["control_neighbors"]["omitted_atoms"]
        )


def test_rotamers_keep_rejected_preparations_and_score_only_valid_geometries():
    data = _load("pdz3-peptide-rotamers", compressed=True)
    assert data["max_attempts"] == 32
    for code, result in data["cases"].items():
        assert result["build"]["steric_screen"]["n_overlaps"] > 0
        assert result["search"]["search_complete"]
        accepted = [r["rank"] for r in result["placements"] if r["accepted"]]
        assert result["chosen_rank"] == (accepted[0] if accepted else None)
        assert accepted == ([1] if code == "5HF1" else [])
        for row in result["placements"]:
            assert row["accepted"] == ("relative" in row)
            if row["accepted"]:
                assert (
                    not row["screen"]["n_overlaps"]
                    and not row["screen"]["n_pairs_unassessed"]
                )


def test_independent_crystal_loop_predictions_keep_pair_axes():
    data = _load("streptavidin-loop", compressed=True)
    assert len(data["comparisons"]) == 8
    assert data["loop"] == list(range(45, 53))
    apo, holo = (data["structures"][code]["chains"] for code in ("3RY1", "3RY2"))
    for key, pair in data["comparisons"].items():
        left, right = key.split("/")
        a, b = apo[left], holo[right]
        assert set(a) & set(b) == set(map(str, pair["shared"]))
        for kind, result in pair["readout"].items():
            loop, back = [], []
            for i in pair["shared"]:
                (loop if i in data["loop"] else back).append(
                    b[str(i)][kind] - a[str(i)][kind]
                )
            excess = float(np.mean(loop) - np.mean(back))
            assert result["excess"] == pytest.approx(excess)
            assert excess < 0


def test_hp35_and_topomt_receipts_preserve_remaining_gaps():
    hp = _load("hp35-refinement")
    earlier = json.loads((ROOT / "2026-12-31-hp35-motion.json").read_bytes())
    assert hp["max_iterations"] == 900
    assert [r["converged"] for r in hp["optimizer_reports"]] == [False, True]
    final, control = hp["measurements"], earlier["measurements"]
    assert (
        final["proposal_coordinates_digest"] == control["proposal_coordinates_digest"]
    )
    for row, short in zip(final["rows"], control["rows"], strict=True):
        assert row["draw"]["proposal_index"] == short["draw"]["proposal_index"]
        assert row["proposal"]["projection"] == short["proposal"]["projection"]
        assert row["proposal"]["node_rms_nm"] == short["proposal"]["node_rms_nm"]
        assert (
            row["proposal"]["limiting_bond"]["proposal_nm"]
            == short["proposal"]["limiting_bond"]["proposal_nm"]
        )
        assert (
            row["proposal"]["new_close_pairs"] == row["final"]["new_close_pairs"] == []
        )
    data = _load("3pgf-point-receipt")
    assert len(data["captures"]) == 4
    assert data["physical_walls"] == data["transformed_views"] == "unmeasured"
    for case in data["captures"].values():
        for ring, row in case["observations"].items():
            margin = data["independent_ray_margins_nm"][case["view"]][ring][
                str(case["probe_angstrom"])
            ]
            assert row["access"] == "open" and margin > 0
            assert row["fit_interval_nm"][0] > case["probe_angstrom"] / 10
            assert case["opening"]["atom_indices"]
