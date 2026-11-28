"""Verify the archived 181L handoff, native site mapping and steric controls."""

import json
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
import pytest
from molsysmt import pyunitwizard as puw
from pyunitwizard.record import QuantityRecord

import elastnetmt as enm


@pytest.fixture(scope="module")
def site_pilot(tmp_path_factory):
    example = (
        Path(__file__).resolve().parents[2] / "examples" / "ensemble_interface_181l.py"
    )
    if not example.is_file():
        pytest.skip("Requires the source-checkout 181L example.")
    bmt = pytest.importorskip("bindingmt")
    pytest.importorskip("pharmacophoremt.io")
    pytest.importorskip("pharmacophoremt.screening")
    pytest.importorskip("rdkit")
    if not hasattr(bmt.BindingSite, "resolve_region"):
        pytest.skip("Requires BindingMT's public site-region projection.")

    from examples.ensemble_interface_181l import run_site_pilot

    paths = []
    load = enm.SampledConformations.load

    def tracked_load(cls, path):
        paths.append(Path(path))
        return load(path)

    output = tmp_path_factory.mktemp("181l") / "pilot"
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(enm.SampledConformations, "load", classmethod(tracked_load))
        run_site_pilot(output)
    report = json.loads((output / "report.json").read_text())
    archive = output / report["ensemble"]
    assert paths == [archive]
    return output, report


def test_181l_site_pilot_replays_archive_and_isolates_exclusion_veto(site_pilot):
    from bindingmt import BindingSite
    from pharmacophoremt.io import load_json
    from pharmacophoremt.screening import PoseEvaluator

    output, report = site_pilot
    for name, digest in report["files"].items():
        assert sha256((output / name).read_bytes()).hexdigest() == digest

    ensemble = enm.SampledConformations.load(output / report["ensemble"])
    system = ensemble.molecular_system
    xyz = puw.get_value(msm.get(system, coordinates=True), to_unit="nm")
    assert xyz.shape == (4, 1441, 3)
    ligand = msm.select(system, selection='group_name == "BNZ"')
    np.testing.assert_array_equal(
        xyz[:, ligand], np.broadcast_to(xyz[0, ligand], (4, 6, 3))
    )
    prepared = msm.h5msm.read(str(output / report["benzene"]))
    reference = None
    expected_members = None
    for index, row in enumerate(report["structures"]):
        assert row["parent"] == ensemble.parents[index]
        assert row["generation"] == ensemble.generations[index]
        region = BindingSite.region_from_dict(
            json.loads((output / row["region"]).read_text()), experimental=True
        )
        projection = region["projection"]
        members = projection["exported_target_atom_indices"]
        assert projection["coverage"] == row["coverage"] == "complete"
        assert projection["axes"]["target_structure_index"] == index
        assert projection["axes"]["target_to_source"] == [0] * 4
        assert len(members) == 35
        if expected_members is None:
            expected_members = members
        assert members == expected_members

        distances = np.linalg.norm(
            xyz[index, members, None] - xyz[index, ligand], axis=-1
        )
        pairs = {
            (members[i], int(ligand[j]))
            for i, j in zip(*np.where(distances <= 0.4), strict=True)
        }
        if reference is None:
            reference = pairs
            assert len(reference) == report["reference_contact_count"] == 18
        assert set(map(tuple, row["contacts"]["retained"])) == reference & pairs
        assert set(map(tuple, row["contacts"]["gained"])) == pairs - reference
        assert set(map(tuple, row["contacts"]["lost"])) == reference - pairs

        query = load_json(str(output / row["query"]))
        positions = query.metadata["excluded_volumes"]["global_site_indices"]
        assert len(positions) == row["exclusion_sites"] == 35
        assert (
            query.metadata["receptor_region"]["sha256"]
            == report["files"][row["region"]]
        )
        for position in positions:
            sphere = query.interaction_sites[position]
            atom = sphere.metadata["atom_indices"][0]
            assert atom in members and sphere.metadata["structure_index"] == index
            np.testing.assert_allclose(
                puw.get_value(sphere.center, to_unit="nm"), xyz[index, atom], atol=1e-13
            )

        assert row["observed"] == {
            "status": "matched",
            "fit_value": 1.0,
            "missing_essential_sites": [],
            "clash_count": 0,
        }
        assert row["clash"]["status"] == "not_matched"
        assert row["clash"]["fit_value"] == 1.0
        assert row["clash"]["missing_essential_sites"] == []
        assert row["clash"]["clash_count"] >= 1
        if index == 1:
            controls = json.loads((output / row["controls"]).read_text())
            translation = QuantityRecord.from_dict(
                controls["clash_placement"]["translation"]
            ).to_quantity(
                field="181l_site_pilot.clash_translation",
                unit="nm",
                dimensionality={"[L]": 1},
            )
            control = msm.structure.translate(prepared, translation=translation)
            result = PoseEvaluator(query).evaluate(control)
            assert result["status"] == "not_matched" and result["fit_value"] == 1.0
            assert (
                result["excluded_volume_clashes"]
                == controls["clash"]["excluded_volume_clashes"]
            )


def test_181l_screen_matches_direct_geometry_and_evaluation_budgets(
    site_pilot, tmp_path, monkeypatch
):
    from pharmacophoremt.screening import PoseEvaluator

    from examples.ensemble_interface_181l import run_site_screen

    pilot, pilot_report = site_pilot
    evaluate = PoseEvaluator.evaluate
    calls = []

    def record_evaluation(self, pose, *, pose_id):
        calls.append((self, pose_id))
        return evaluate(self, pose, pose_id=pose_id)

    monkeypatch.setattr(PoseEvaluator, "evaluate", record_evaluation)
    output = tmp_path / "screen"
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        report = run_site_screen(pilot, output)

    assert report["budget"] == {
        "static_structure_index": 0,
        "poses": 512,
        "groups": 128,
        "poses_per_group": 4,
        "evaluations_per_arm": 512,
        "static_counts_in_structure_order": [512, 0, 0, 0],
        "ensemble_counts_in_structure_order": [128] * 4,
    }
    assert len(calls) == 1024
    assert (
        report["pilot"]["report_sha256"]
        == sha256((pilot / "report.json").read_bytes()).hexdigest()
    )
    path = output / report["evaluations"]
    assert sha256(path.read_bytes()).hexdigest() == report["files"][path.name]
    ledger = json.loads(path.read_text())
    translations = QuantityRecord.from_dict(ledger["translations"]).to_quantity(
        field="181l_site_screen.translations", unit="nm", dimensionality={"[L]": 1}
    )
    offsets = puw.get_value(translations, to_unit="nm")
    assert len(set(map(tuple, offsets))) == 512
    np.testing.assert_allclose(np.unique(offsets), np.arange(-0.35, 0.4, 0.1))

    ensemble = enm.SampledConformations.load(pilot / pilot_report["ensemble"])
    coordinates = puw.get_value(
        msm.get(ensemble.molecular_system, coordinates=True), to_unit="nm"
    )
    benzene = msm.h5msm.read(str(pilot / pilot_report["benzene"]))
    ligand = puw.get_value(msm.get(benzene, coordinates=True), to_unit="nm")[0]
    aromatic_match = np.linalg.norm(offsets, axis=-1) <= 0.4
    site_atoms = []
    for row in pilot_report["structures"]:
        region = json.loads((pilot / row["region"]).read_text())
        site_atoms.append(region["projection"]["exported_target_atom_indices"])
    centers = coordinates[np.arange(4)[:, None], site_atoms]
    placed = ligand[None, :, :] + offsets[:, None, :]
    distances = np.linalg.norm(
        placed[None, :, :, None] - centers[:, None, None, :], axis=-1
    )
    clash_counts = (distances < 0.12).sum(axis=(-1, -2))

    evaluators = {}
    static_groups, ensemble_groups = [], []
    for group in ledger["groups"]:
        assert {row["ensemble_structure_index"] for row in group} == {0, 1, 2, 3}
        for row in group:
            pose = row["pose_index"]
            index = row["ensemble_structure_index"]
            assert calls[2 * pose] == (calls[0][0], pose)
            assert calls[2 * pose + 1] == (
                evaluators.setdefault(index, calls[2 * pose + 1][0]),
                pose,
            )
            for arm, receptor in (("static", 0), ("ensemble", index)):
                clash_count = clash_counts[receptor, pose]
                matched = aromatic_match[pose] and not clash_count
                assert row[arm]["status"] == ("matched" if matched else "not_matched")
                assert row[arm]["fit_value"] == float(aromatic_match[pose])
                assert row[arm]["clash_count"] == clash_count
        static_groups.append(any(row["static"]["status"] == "matched" for row in group))
        ensemble_groups.append(
            any(row["ensemble"]["status"] == "matched" for row in group)
        )

    assert len(set(evaluators.values())) == 4
    assert evaluators[0] is calls[0][0]
    assert report["group_matches"]["static_matched"] == sum(static_groups)
    assert report["group_matches"]["ensemble_matched"] == sum(ensemble_groups)
    assert report["group_matches"]["matched_only_by_ensemble"] == sum(
        ensemble and not static
        for static, ensemble in zip(static_groups, ensemble_groups, strict=True)
    )
