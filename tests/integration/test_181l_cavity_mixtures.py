from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def mixture_example():
    source_root = Path(__file__).resolve().parents[2]
    if not (source_root / "examples/cavity_mixtures_181l.py").is_file():
        pytest.skip("Requires the source-checkout 181L mixtures example.")

    from examples import cavity_mixtures_181l

    return cavity_mixtures_181l


def test_mixture_joint_fit_preserves_signed_weights_on_the_nodal_rms_basis(
    mixture_example,
):
    directions = np.array(
        [[[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]], [[1.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]]
    )
    local = np.array([[1.0, 0.0, 0.0], [1.0, 1.0, 0.0] / np.sqrt(1.5)])
    coefficients = np.array([-0.25, 0.6])
    displacement = coefficients @ local
    weights = mixture_example._fit_mixture(directions, [0], displacement)
    np.testing.assert_allclose(weights, coefficients / np.linalg.norm(coefficients))

    with pytest.raises(ValueError, match="independent modes"):
        mixture_example._fit_mixture(directions[[0, 0]], [0], displacement)


def test_winner_selection_uses_training_target_mode_count_and_positive_amplitude(
    mixture_example,
):
    winners = mixture_example._select_paths(
        {
            ("first", (1, 2)): [0.0, 0.2, 0.12, 0.13],
            ("first", (1, 3)): [0.0, 0.18, 0.15, 0.14],
            ("first", (1, 2, 3)): [0.0, 0.17, 0.1, 0.13],
            ("second", (3, 4)): [0.0, 0.05, 0.09, 0.1],
        }
    )
    assert winners == [
        {
            "state": "first",
            "mode_count": 2,
            "matched_amplitude": {"mode_indices": [1, 3], "structure_index": 1},
            "best_in_sweep": {"mode_indices": [1, 2], "structure_index": 2},
        },
        {
            "state": "first",
            "mode_count": 3,
            "matched_amplitude": {"mode_indices": [1, 2, 3], "structure_index": 1},
            "best_in_sweep": {"mode_indices": [1, 2, 3], "structure_index": 2},
        },
        {
            "state": "second",
            "mode_count": 2,
            "matched_amplitude": {"mode_indices": [3, 4], "structure_index": 1},
            "best_in_sweep": {"mode_indices": [3, 4], "structure_index": 1},
        },
    ]
