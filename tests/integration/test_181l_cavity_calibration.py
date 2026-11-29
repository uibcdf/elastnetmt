from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


def test_anchor_identity_retains_every_containing_dfnd_tetrahedron():
    source_root = Path(__file__).resolve().parents[2]
    if not (source_root / "examples/cavity_calibration_181l.py").is_file():
        pytest.skip("Requires the source-checkout 181L calibration example.")

    from examples.cavity_calibration_181l import _anchor_tetrahedra

    mesh = SimpleNamespace(
        points=np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [0.0, 0.0, -1.0],
                [1.0, 1.0, 0.0],
            ]
        ),
        simplices=np.array([[0, 1, 2, 3], [0, 1, 2, 4], [0, 1, 2, 5]]),
    )

    assert _anchor_tetrahedra(mesh, [0.2, 0.2, 0.2]) == [0]
    assert _anchor_tetrahedra(mesh, [0.2, 0.2, -0.2]) == [1]
    assert _anchor_tetrahedra(mesh, [0.2, 0.2, 0.0]) == [0, 1]
    assert _anchor_tetrahedra(mesh, [0.8, 0.8, 0.2]) == []
    assert _anchor_tetrahedra(mesh, [2.0, 2.0, 2.0]) == []
