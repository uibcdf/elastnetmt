"""Match the molecular inputs of the reference scripts without their external solvers."""

import numpy as np
import pytest
from molsysmt.native import Structures

from devtools import distant_springs, membrane_reference
from elastnetmt import pyunitwizard as puw


@pytest.fixture
def sample():
    xyz = np.array([[0, 3, 0], [50, 20, 70], [0, 0, 0], [0, 3, 4], [6, 0, 0]], float)
    structures = Structures(
        coordinates=puw.quantity(np.stack([xyz, 2 * xyz]), "angstrom")
    )
    with puw.context(standard_units=["pm", "ps", "kJ/mol"]):
        yield structures, np.array([2, 3, 0, 4])


def test_domain_centers_on_mapped_nodes(sample):
    system, nodes = sample
    separation = distant_springs.anchor_separation(system, nodes, ([0, 3], [1, 2]))
    # Centroids in the first structure are (3, 0, 0) and (0, 3, 2) Å.
    assert separation == pytest.approx(np.sqrt(22))


def test_membrane_center_excludes_unselected_atoms(sample):
    system, nodes = sample
    center = membrane_reference._center(system, nodes)
    np.testing.assert_allclose(center, [1.5, 1.5, 1])


def test_encom_landmark_pair_order(sample):
    pytest.importorskip("ackredit")
    from devtools import encom_reference

    system, nodes = sample
    distances = encom_reference.landmark_distances(
        system, nodes, [(0, 1), (1, 2), (0, 2)]
    )
    np.testing.assert_allclose(distances, [5, 4, 3])
