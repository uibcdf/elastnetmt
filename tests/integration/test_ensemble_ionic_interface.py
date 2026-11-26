"""Check the native MolSysMT, BindingMT and PharmacophoreMT round trip."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest
from molsysmt import pyunitwizard as puw


def test_ionic_ensemble_preserves_positive_and_evaluated_empty_frames(tmp_path):
    import molsysmt as msm

    example = (
        Path(__file__).resolve().parents[2] / "examples" / "ensemble_ionic_interface.py"
    )
    if not example.is_file():
        pytest.skip("Requires the source-checkout ensemble example.")
    bmt = pytest.importorskip("bindingmt")
    pmt = pytest.importorskip("pharmacophoremt")
    pytest.importorskip("rdkit")
    if not hasattr(bmt, "characterize_interface_interactions"):
        pytest.skip("Requires BindingMT's experimental native ionic interface.")

    from examples.ensemble_ionic_interface import run

    output = tmp_path / "ionic-ensemble"
    run(output)
    report = json.loads((output / "report.json").read_text(encoding="utf-8"))
    for filename, digest in report["files"].items():
        assert sha256((output / filename).read_bytes()).hexdigest() == digest
    system = msm.h5msm.read(str(output / "ensemble.h5msm"))
    receptor, ligand = (report["participants"][name] for name in ("receptor", "ligand"))
    assert report["sampled_to_source_atom_indices"] == receptor
    assert tuple(msm.get(system, n_atoms=True, n_structures=True)) == (39, 3)

    xyz = puw.get_value(msm.get(system, element="atom", coordinates=True), to_unit="nm")
    np.testing.assert_array_equal(
        xyz[:, ligand], np.broadcast_to(xyz[0, ligand], xyz[:, ligand].shape)
    )
    nz = msm.select(system, selection='group_index == 1 and atom_name == "NZ"')[0]
    oxygens = msm.select(system, selection=ligand, mask='atom_type == "O"')
    distances = np.linalg.norm(xyz[:, nz, None] - xyz[:, oxygens], axis=-1).min(axis=1)
    np.testing.assert_allclose(distances[0], 0.39, atol=1e-12)
    np.testing.assert_array_equal(distances <= 0.4, [True, True, False])
    assert [frame["parent"] for frame in report["frames"]] == [-1, 0, 0]

    for frame, entry in enumerate(report["frames"]):
        label = entry["analysis"]
        native = system.interactions[label]
        expected_count = int(distances[frame] <= 0.4)
        np.testing.assert_array_equal(native.atom_source_indices, np.arange(39))
        np.testing.assert_array_equal(native.structure_source_indices, np.arange(3))
        assert native.evaluated_structure_indices.tolist() == [frame]
        assert native.n_interactions == entry["ionic_occurrences"] == expected_count
        assert native.parameters["attribution"]["portable"]["items"]

        original = bmt.BindingInterface.read(
            output / entry["observation"], experimental=True
        )
        replay = bmt.characterize_interface_interactions(
            system,
            participants=report["participants"],
            grouping=[["receptor"], ["ligand"]],
            analysis_names=[label],
            structure_index=frame,
            source_id=report["source"]["id"],
        )
        assert original.interaction_analyses == replay.interaction_analyses
        scoped = original.interaction_analyses[label]
        assert scoped["evaluated_structure_indices"] == [frame]
        np.testing.assert_allclose(
            scoped["measurements"]["distance"]["values"],
            [distances[frame]] if expected_count else [],
            atol=1e-12,
        )

        hypothesis_path = output / entry["pharmacophore"]
        hypothesis = pmt.io.load_json(str(hypothesis_path))
        assert (
            hypothesis.n_interaction_sites
            == entry["pharmacophore_sites"]
            == expected_count
        )
        assert hypothesis.metadata["attribution"]
        linked = bmt.BindingInterface.read(
            output / entry["interface"], experimental=True
        )
        assert linked.to_dict()["derivation"]["parents"] == [original.record_id]
        association = linked.to_dict()["site_refs"][0]
        assert association["reference"] == {
            "uri": hypothesis_path.name,
            "sha256": report["files"][hypothesis_path.name],
        }
        if expected_count:
            site = hypothesis.interaction_sites[0]
            assert site.feature_name == "negative charge"
            assert site.metadata["source_geometry_atom_indices"] == list(oxygens)
            np.testing.assert_allclose(
                puw.get_value(site.center, to_unit="nm"),
                xyz[frame, oxygens].mean(axis=0),
                atol=1e-12,
            )
            assert association["sites"][0]["contributors"] == [
                {"analysis_label": label, "relation_index": 0, "occurrence_index": 0}
            ]
        else:
            assert scoped["observations"] == association["sites"] == []
