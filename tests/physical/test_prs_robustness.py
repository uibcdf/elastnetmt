"""Analytic controls for aligned PRS sweeps, missing entries and tied ranks."""

from dataclasses import replace

import numpy as np
import pytest

from elastnetmt import (
    ArgumentError,
    PerturbationResponse,
    PRSRobustness,
    summarize_prs_robustness,
)


def response(matrix, sources=(10, 20), receivers=(10, 20, 30, 40, 50)):
    matrix = np.asarray(matrix, dtype=float)
    return PerturbationResponse(
        np.nan_to_num(matrix),
        matrix,
        np.asarray(sources),
        np.asarray(receivers),
        np.zeros(len(sources)),
        np.zeros(len(receivers)),
        3,
        5,
        True,
        {"version": "original-producer"},
        {"boundary": "isolated"},
    )


def test_prs_robustness_replays_explicitly_mapped_archives_and_handles_tied_ranks(
    tmp_path,
):
    reference = response([[1, 1, 1, 1, np.nan], [1, 1, 1, 1, np.nan]])
    archive = tmp_path / "reference.npz"
    reference.save(archive)
    atom_map = {10: 401, 20: 402, 30: 503, 40: 504, 50: 600}
    sources = [402, 401]
    receivers = [600, 401, 503, 504, 402]
    first = response(
        [[np.nan, 3, 5, np.nan, 1], [np.nan, 1, 5, 1, 3]], sources, receivers
    )
    second = response([[np.nan, 0, 3, 1, 1], [np.nan, 1, 3, 7, 1]], sources, receivers)

    result = summarize_prs_robustness(
        {"missing": None, "short": archive, "long": reference},
        {"long": second, "short": first, "missing": None},
        atom_map=atom_map,
        top_k=2,
    )
    assert result.configurations == ("missing", "short", "long")
    assert result.reference_configuration == "short"
    assert result.unavailable_configurations == ("missing",)
    np.testing.assert_array_equal(result.reference_atoms, [10, 20, 30, 40, 50])
    np.testing.assert_array_equal(result.member_atoms, [401, 402, 503, 504, 600])
    np.testing.assert_allclose(
        result.deltas,
        [[np.nan] * 5, [2, 2, 4, 0, np.nan], [-1, 0, 2, 3, np.nan]],
    )
    np.testing.assert_allclose(result.median_delta, [0.5, 1, 3, 1.5, np.nan])
    np.testing.assert_array_equal(result.positive, [1, 1, 2, 1, 0])
    np.testing.assert_array_equal(result.negative, [1, 0, 0, 0, 0])
    np.testing.assert_array_equal(result.zero, [0, 1, 0, 1, 0])
    np.testing.assert_array_equal(result.observed, [2, 2, 2, 2, 0])
    np.testing.assert_array_equal(result.undefined, [0, 0, 0, 0, 2])
    np.testing.assert_allclose(result.rank_min, [2, 2, 1, 1, np.nan])
    np.testing.assert_allclose(result.rank_max, [3, 4, 2, 4, np.nan])
    np.testing.assert_array_equal(result.top_k_count, [1, 1, 2, 1, 0])
    np.testing.assert_allclose(result.top_k_fraction, [0.5, 0.5, 1, 0.5, np.nan])
    assert list(result.rows())[-1]["rank_max"] is None
    assert result.input_attribution["short"]["reference"] == reference.attribution
    first.attribution["version"] = "changed"
    assert result.input_attribution["short"]["member"]["version"] == "original-producer"

    saved = tmp_path / "comparison.npz"
    result.save(saved)
    restored = PRSRobustness.load(saved)
    np.testing.assert_array_equal(restored.deltas, result.deltas)
    np.testing.assert_array_equal(
        restored.member_source_atoms, result.member_source_atoms
    )
    assert list(restored.rows()) == list(result.rows())
    assert restored.configurations == result.configurations
    assert restored.unavailable_configurations == ("missing",)
    assert restored.parameters == result.parameters
    assert restored.parameters["unit"] == "dimensionless"
    assert restored.parameters["inputs"]["short"]["member"]["n_modes"] == 3
    assert restored.input_attribution == result.input_attribution
    assert restored.attribution == result.attribution

    selected = summarize_prs_robustness(
        {"short": archive},
        {"short": first},
        atom_map=atom_map,
        source_atoms=[10],
        top_k=5,
    )
    np.testing.assert_allclose(selected.deltas[0], [np.nan, 2, 4, 0, np.nan])
    np.testing.assert_array_equal(selected.top_k_count, [0, 1, 1, 0, 0])


def test_prs_robustness_refuses_unpaired_axes_and_unavailable_normalization():
    reference = response([[1] * 5, [1] * 5])
    member = replace(reference, receiver_atoms=np.array([10, 20, 30, 40, 60]))
    with pytest.raises(ArgumentError, match="same mapped sources and receivers"):
        summarize_prs_robustness({"case": reference}, {"case": member})
    with pytest.raises(ArgumentError, match="one-to-one"):
        summarize_prs_robustness(
            {"case": reference},
            {"case": reference},
            atom_map={10: 10, 20: 20, 30: 30, 40: 40, 50: 40},
        )
    unnormalized = replace(reference, normalized=False)
    with pytest.raises(ArgumentError, match="self-normalized"):
        summarize_prs_robustness({"case": reference}, {"case": unnormalized})
    raw = summarize_prs_robustness(
        {"case": reference}, {"case": unnormalized}, measure="raw", top_k=10
    )
    np.testing.assert_array_equal(raw.zero, [1] * 5)
    np.testing.assert_array_equal(raw.top_k_count, [0] * 5)


@pytest.mark.parametrize("field", ["source_atoms", "receiver_atoms"])
@pytest.mark.parametrize("invalid_axis", [[-1, 3], [3, 3], [3, 999]])
def test_prs_rejects_invalid_archived_axes(network_pdb, tmp_path, field, invalid_axis):
    from elastnetmt import GaussianNetworkModel, load_result

    result = GaussianNetworkModel(network_pdb).perturbation_response([5, 3], [3, 7])
    path = tmp_path / "response.npz"
    result.save(path)
    with np.load(path, allow_pickle=False) as source:
        contents = dict(source)
    contents[field] = np.array(invalid_axis)
    np.savez(path, **contents)
    with pytest.raises(ArgumentError, match="path"):
        load_result(path)


def test_external_prs_checks_membership_by_identity(tmp_path):
    from elastnetmt import load_result, prs_from_covariance
    from elastnetmt import pyunitwizard as puw

    result = prs_from_covariance(
        puw.quantity(np.eye(9), "nm**2"),
        atom_indices=[31, 17, 42],
        layout="node-major",
        alignment="fixed",
        sources=[2, 0],
        receivers=[1],
    )
    path = tmp_path / "external.npz"
    result.save(path)
    np.testing.assert_array_equal(load_result(path).source_atoms, [42, 31])
    with pytest.raises(ArgumentError, match="path"):
        replace(result, receiver_atoms=np.array([1])).save(tmp_path / "bad.npz")
