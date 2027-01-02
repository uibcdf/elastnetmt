"""Witnesses on the same saved parent and retained proposal before and after a callback."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw


def _sample(**kwargs):
    file = msm.systems["chicken villin HP35"]["chicken_villin_HP35.h5msm"]
    model = enm.AnisotropicNetworkModel(file, cutoff="12 angstrom", pbc=False)
    return enm.sample_conformations(
        model,
        mode_indices=[0, 2],
        relative_coefficients=[[-1, 0], [1, 1]],
        amplitude="0.2 angstrom",
        max_parents=2,
        cluster_radius="0.001 angstrom",
        clustering="average",
        interpolation_scope="component",
        **kwargs,
    )


def _xyz(system):
    return puw.get_value(msm.get(system, coordinates=True), to_unit="nm").copy()


def _tip(x):
    direction = x[7] - x[6]
    return x[6] + 0.3 * direction / np.linalg.norm(direction)


@pytest.mark.parametrize("unit", ["nm", "angstrom"])
def test_retained_archive_roundtrips_between_length_policies(unit, tmp_path):
    path = tmp_path / "hp35.npz"

    def policy(length):
        return puw.context(
            standard_units=[length, "ps", "radians", "K", "kJ/mol", "kJ/mol/nm", "1/ps"]
        )

    with policy(unit):
        samples = _sample(
            generations=1, output_selection="all", retain_proposal_coordinates=True
        )
        samples.save(path)
    for other in ("nm", "angstrom"):
        with policy(other):
            reopened = enm.load_result(path)
            np.testing.assert_array_equal(
                reopened.proposal_coordinates_nm, samples.proposal_coordinates_nm
            )
            np.testing.assert_array_equal(reopened.atom_indices, samples.atom_indices)
            np.testing.assert_array_equal(reopened.parents, samples.parents)
            assert reopened.proposal_history == samples.proposal_history
            proposal = reopened.get_proposal_system()
            np.testing.assert_allclose(
                _xyz(proposal), samples.proposal_coordinates_nm, rtol=2e-15, atol=0
            )
            assert msm.get(proposal, element="bond", bonded_atom_pairs=True) == msm.get(
                reopened.molecular_system, element="bond", bonded_atom_pairs=True
            )
            xyz = _xyz(proposal)
            xyz[1, 0, 0] += 1e-5
            msm.set(proposal, coordinates=puw.quantity(xyz, "nm"))
            reopened.save(tmp_path / f"copy-{other}.npz")
            msm.set(reopened.molecular_system, coordinates=puw.quantity(xyz, "nm"))
            with pytest.raises(enm.ArgumentError, match="proposal history"):
                reopened.save(tmp_path / "changed-final.npz")


def test_saved_proposals_follow_actual_retained_draw_and_final_parent(tmp_path):
    inputs = []

    def displace(candidate):
        x = _xyz(candidate)
        inputs.append(x[0].copy())
        x += [0.15, 0, -0.02]
        x[0, 1] = x[0, 0] + [0.05, 0, 0]
        msm.set(candidate, coordinates=puw.quantity(x, "nm"))
        return candidate

    path = tmp_path / "motion.npz"
    result = _sample(
        generations=2,
        output_selection="all",
        refine=displace,
        retain_proposal_coordinates=True,
    )
    result.save(path)
    saved = enm.load_result(path)
    xyz = _xyz(saved.molecular_system)
    assert len(inputs) > len(xyz) - 1 == 4
    assert saved.parents[3] != 0
    report = enm.inspect_sampled_motion(path, [6, 7], projection_distance="0.3 nm")
    aligned = enm.inspect_sampled_motion(
        saved, [6, 7], projection_fit_atoms=saved.node_atom_indices
    )
    json.dumps(report, allow_nan=False)
    assert report["projection_atoms"] == [6, 7]
    assert report["heavy_atoms"] == 299
    assert report["heavy_bonds"] > 290
    assert report["attribution"]["uses"]
    assert report["mode_indices"] == [0, 2]
    first_parent = int(saved.parents[3])
    access = enm.compare_refinement_access(
        path,
        [(0, "closed"), (first_parent, "open"), (3, "closed")],
        {0: "closed", first_parent: "closed", 3: "open"},
        projection_atoms=[6, 7],
    )
    assert access["rows"][2]["access"] == {
        "proposal": "closed",
        "final": "open",
        "final_parent": "closed",
        "change": "gained",
    }
    assert access["rows"][1]["draw"] == report["rows"][1]["draw"]
    assert (
        access["access"]["counts"]["gained"] == access["access"]["counts"]["lost"] == 1
    )
    assert access["access"]["counts"]["unknown"] == 2
    assert access["access"]["difference_bounds"] == [-0.5, 0.5]
    assert "transitions" not in access["access"]["proposal"]
    with pytest.raises(enm.ArgumentError, match="shared reference"):
        enm.compare_refinement_access(path, {0: "open"}, {0: "closed"})
    assert (
        report["proposal_coordinates_digest"]
        == saved.parameters["proposal_coordinates_digest"]
    )
    assert report["refinement"].endswith("displace")
    assert not report["representative_dynamics"]
    report["mode_indices"][0] = 99
    assert saved.parameters["mode_indices"] == [0, 2]
    bonds = np.array(
        msm.get(saved.molecular_system, element="bond", bonded_atom_pairs=True)
    )
    heavy = msm.select(saved.molecular_system, selection='atom_type!="H"')
    bonds = bonds[np.isin(bonds, heavy).all(axis=1)]

    def lengths(x):
        return np.linalg.norm(x[bonds[:, 0]] - x[bonds[:, 1]], axis=1)

    for i, row in enumerate(report["rows"], start=1):
        draw = row["draw"]
        assert draw["structure_index"] == i
        parent = xyz[draw["parent_structure_index"]]
        raw = inputs[draw["proposal_index"]]
        np.testing.assert_array_equal(saved.proposal_coordinates_nm[i], raw)
        for stage, x in (("proposal", raw), ("final", xyz[i])):
            obs = row[stage]
            worst = obs["limiting_bond"]
            changes = lengths(x) - lengths(parent)
            j = np.argmax(abs(changes))
            assert worst["atom_indices"] == bonds[j].tolist()
            assert worst["change_nm"] == pytest.approx(changes[j])
            assert worst["proposal_nm"] == pytest.approx(lengths(raw)[j])
            assert worst["final_nm"] == pytest.approx(lengths(xyz[i])[j])
            np.testing.assert_allclose(
                obs["projection"]["displacement_nm"], _tip(x) - _tip(parent), atol=1e-14
            )
        assert row["proposal"]["node_rms_nm"] == pytest.approx(draw["node_rms_nm"])
        assert row["final"]["node_rms_nm"] == pytest.approx(draw["refined_node_rms_nm"])
        if i < 3:
            assert [0, 1] in row["final"]["new_close_pairs"]
            assert [0, 1] not in row["proposal"]["new_close_pairs"]
            assert row["final"]["limiting_bond"]["atom_indices"] == [0, 1]
        else:
            assert [0, 1] not in row["final"]["new_close_pairs"]
        fitted = aligned["rows"][i - 1]
        np.testing.assert_allclose(
            fitted["final"]["projection"]["displacement_nm"],
            fitted["proposal"]["projection"]["displacement_nm"],
            atol=1e-12,
        )
    np.testing.assert_array_equal(xyz, _xyz(saved.molecular_system))
    # A modified non-node passes a node-only RMS check.
    with np.load(path, allow_pickle=False) as archive:
        fields = dict(archive)
    fields["proposal_coordinates_nm"][1, 0, 0] += 0.0001
    np.savez(tmp_path / "changed.npz", **fields)
    with pytest.raises(enm.ArgumentError, match="unchanged original proposals"):
        enm.load_result(tmp_path / "changed.npz")


def test_relaxed_parent_controls_follow_explicit_lineage_and_keep_missing_parents(
    tmp_path,
):
    samples = _sample(
        generations=2, output_selection="all", retain_proposal_coordinates=True
    )
    indices = sorted(set(samples.parents[1:]), reverse=True)
    assert indices[-1] == 0 and len(indices) >= 2
    parents = samples.molecular_system
    xyz = _xyz(parents)
    control = msm.extract(parents, structure_indices=indices)
    control_xyz = xyz[indices] + np.arange(1, len(indices) + 1)[:, None, None] * [
        0.1,
        0.02,
        -0.03,
    ]
    control_xyz[0, 1] = control_xyz[0, 0] + [0.04, 0, 0]
    msm.set(control, coordinates=puw.quantity(control_xyz, "nm"))
    path = tmp_path / "samples.npz"
    samples.save(path)
    control_path = tmp_path / "relaxed-parents.h5msm"
    msm.convert(control, to_form=control_path)

    original = enm.inspect_sampled_motion(samples, [6, 7])
    result = enm.inspect_sampled_motion(
        path,
        [6, 7],
        relaxed_parents=control_path,
        relaxed_parent_structure_indices=indices,
    )
    nodes = samples.node_atom_indices
    for i, (old, row) in enumerate(
        zip(original["rows"], result["rows"], strict=True), 1
    ):
        assert {key: row[key] for key in old} == old
        parent = samples.parents[i]
        j = indices.index(parent)
        moved = row["relaxed_parent"]
        adjusted = row["final_vs_relaxed_parent"]
        assert (
            adjusted["control_structure_index"] == moved["control_structure_index"] == j
        )
        np.testing.assert_allclose(
            moved["projection"]["displacement_nm"],
            _tip(control_xyz[j]) - _tip(xyz[parent]),
        )
        np.testing.assert_allclose(
            adjusted["projection"]["displacement_nm"],
            _tip(xyz[i]) - _tip(control_xyz[j]),
        )
        shift = xyz[i, nodes] - control_xyz[j, nodes]
        assert adjusted["node_rms_nm"] == pytest.approx(
            np.sqrt(np.mean(np.sum(shift**2, axis=1)))
        )
        if j == 0:
            assert [0, 1] in moved["new_close_pairs"]
            assert [0, 1] not in adjusted["new_close_pairs"]

    partial = enm.inspect_sampled_motion(
        path,
        relaxed_parents=msm.extract(control, structure_indices=0),
        relaxed_parent_structure_indices=indices[:1],
    )
    for row in partial["rows"]:
        missing = row["draw"]["parent_structure_index"] != indices[0]
        assert (row["relaxed_parent"] is None) == missing
        assert (row["final_vs_relaxed_parent"] is None) == missing

    with pytest.raises(enm.ArgumentError, match="both control"):
        enm.inspect_sampled_motion(path, relaxed_parents=control)
    for wrong in ([False, *indices[1:]], [0] * len(indices), [len(xyz), *indices[1:]]):
        with pytest.raises(enm.ArgumentError, match="relaxed_parent_structure_indices"):
            enm.inspect_sampled_motion(
                path, relaxed_parents=control, relaxed_parent_structure_indices=wrong
            )
    with pytest.raises(enm.ArgumentError, match="input order"):
        enm.inspect_sampled_motion(
            path, relaxed_parents=control, relaxed_parent_structure_indices=indices[:1]
        )
    wrong = msm.copy(control)
    msm.set(wrong, element="atom", selection=[0], atom_name=["XX"])
    with pytest.raises(enm.ArgumentError, match="ordered atom identities"):
        enm.inspect_sampled_motion(
            path, relaxed_parents=wrong, relaxed_parent_structure_indices=indices
        )
    np.testing.assert_array_equal(_xyz(parents), xyz)
    np.testing.assert_array_equal(_xyz(control), control_xyz)


def test_refinement_access_compares_relaxation_controls_by_saved_parent():
    samples = _sample(
        generations=2, output_selection="all", retain_proposal_coordinates=True
    )
    parents = samples.parents.tolist()
    controls = sorted(set(parents[1:]), reverse=True)
    child_of_second = next(
        i for i, parent in enumerate(parents) if parent == controls[0]
    )
    first = {0: "closed", child_of_second: "closed"}
    final = {0: "closed", 1: "open", child_of_second: "closed"}
    system = msm.extract(samples.molecular_system, structure_indices=controls)
    arguments = dict(relaxed_parents=system, relaxed_parent_structure_indices=controls)

    report = enm.compare_refinement_access(
        samples,
        first,
        final,
        relaxed_parent_observations=[(controls[0], "open")],
        **arguments,
    )
    with puw.context(
        standard_units=["angstrom", "ps", "radians", "K", "kJ/mol", "kJ/mol/nm", "1/ps"]
    ):
        alternate = enm.compare_refinement_access(
            samples,
            first,
            final,
            relaxed_parent_observations={controls[0]: "open"},
            **arguments,
        )
    assert alternate["access"] == report["access"]
    legacy = enm.compare_refinement_access(samples, first, final)
    adjusted = report["access"]["final_vs_relaxed_parent"]
    assert adjusted["counts"]["lost"] == 1
    assert adjusted["counts"]["gained"] == 0
    assert adjusted["paired_coverage"] == 0.25
    assert report["access"]["counts"] == legacy["access"]["counts"]
    assert report["access"]["relaxed_parents"][0] == {
        "parent_structure_index": controls[0],
        "control_structure_index": 0,
        "saved_access": final.get(controls[0], "unknown"),
        "relaxed_access": "open",
    }
    assert report["rows"][0]["access"]["relaxed_parent"] == "unknown"
    matched = report["rows"][child_of_second - 1]
    assert matched["access"]["final_vs_relaxed_parent"] == "lost"
    assert matched["final_vs_relaxed_parent"]["control_structure_index"] == 0

    for observations in (
        [(controls[0], "open"), (controls[0], "closed")],
        [(1, "excluded")],
    ):
        with pytest.raises(enm.ArgumentError, match="relaxed_parent_observations"):
            enm.compare_refinement_access(
                samples,
                first,
                final,
                relaxed_parent_observations=observations,
                **arguments,
            )
    unused = next(i for i in range(len(parents)) if i not in controls)
    with pytest.raises(
        enm.ArgumentError, match="observations for independently relaxed"
    ):
        enm.compare_refinement_access(
            samples,
            first,
            final,
            relaxed_parent_observations={unused: "open"},
            **arguments,
        )


def test_geometry_screen_uses_the_requested_stage_and_reports_missing_bonds(tmp_path):
    def deform(candidate):
        xyz = _xyz(candidate)
        xyz[0, 1] = xyz[0, 0] + [0.04, 0, 0]
        msm.set(candidate, coordinates=puw.quantity(xyz, "nm"))
        return candidate

    samples = _sample(
        generations=1,
        output_selection="all",
        refine=deform,
        retain_proposal_coordinates=True,
    )
    saved = tmp_path / "screen.npz"
    samples.save(saved)
    proposal = enm.screen_sampled_geometry(saved, max_bond_change="0.03 nm")
    final = enm.screen_sampled_geometry(saved, stage="final")
    assert proposal["attempted"] == final["attempted"] == 2
    assert final["counts"]["rejected"] == final["counts"]["bond_strain"] == 2
    assert final["counts"]["new_close_pairs"] == 2
    assert [0, 1] in final["rows"][0]["new_close_pairs"]
    assert [0, 1] not in proposal["rows"][0]["new_close_pairs"]

    node_only = _sample(generations=1, output_selection='atom_name=="CA"')
    unavailable = enm.screen_sampled_geometry(node_only)
    assert unavailable["counts"]["unassessed"] == unavailable["attempted"]
    evidence = enm.screen_sampled_geometry(node_only, stage="final")
    assert evidence["heavy_bonds"] == 0
    assert evidence["counts"]["missing_bond_support"] == evidence["attempted"]
    assert evidence["counts"]["unassessed"] == evidence["attempted"]

    file = msm.systems["chicken villin HP35"]["chicken_villin_HP35.h5msm"]
    model = enm.AnisotropicNetworkModel(file, cutoff="12 angstrom", pbc=False)
    clustered = enm.sample_conformations(
        model,
        mode_indices=[0],
        relative_coefficients=[[-1], [1]],
        amplitude="0.2 angstrom",
        generations=1,
        max_parents=2,
        cluster_radius="10 angstrom",
        output_selection="all",
        retain_proposal_coordinates=True,
    )
    report = enm.screen_sampled_geometry(clustered)
    assert report["attempted"] == 2
    (discarded,) = [
        row for row in report["rows"] if row["draw"]["status"] == "clustered_out"
    ]
    assert discarded["status"] == "unassessed" and discarded["limiting_bond"] is None


def test_node_only_ensemble_reports_missing_coverage_and_uses_source_indices(tmp_path):
    samples = _sample(generations=1)
    with pytest.raises(enm.ArgumentError, match="original proposal coordinates"):
        samples.get_proposal_system()
    path = tmp_path / "nodes.npz"
    samples.save(path)
    assert enm.load_result(path).proposal_coordinates_nm is None
    with pytest.raises(enm.ArgumentError, match="original proposal coordinates"):
        enm.compare_refinement_access(path, {}, {})
    a, b = samples.node_atom_indices[:2]
    report = enm.inspect_sampled_motion(samples, [b, a])
    assert report["projection_atoms"] == [b, a]
    assert report["heavy_bonds"] == 0
    row = report["rows"][0]
    assert row["proposal"] is None
    assert row["final"]["limiting_bond"] is None
    x = _xyz(samples.molecular_system)[0]
    tip = x[1] + 0.3 * (x[0] - x[1]) / np.linalg.norm(x[0] - x[1])
    np.testing.assert_allclose(row["final"]["projection"]["parent_nm"], tip)
    for pair in ([0, 1], [a, a], [a], [True, b], [a, float(b)]):
        with pytest.raises(enm.ArgumentError):
            enm.inspect_sampled_motion(samples, pair)
    with pytest.raises(enm.ArgumentError):
        enm.inspect_sampled_motion(samples, [b, a], projection_fit_atoms=[a, b])
    with pytest.raises(enm.ArgumentError):
        enm.inspect_sampled_motion(samples, close_distance="0 nm")
    assert enm.inspect_sampled_motion(samples)["rows"][0]["final"]["projection"] is None
