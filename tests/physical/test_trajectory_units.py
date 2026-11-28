"""The interpolated eigenvector is dimensionless; amplitude is a length."""

import molsysmt as msm
import numpy as np
import pytest

from elastnetmt import AnisotropicNetworkModel
from elastnetmt import pyunitwizard as puw
from elastnetmt._private import interpolation


@pytest.mark.parametrize("engine", ["vectorized", "rust"])
def test_trajectory_amplitude_and_equivalent_units(monkeypatch, engine):
    import lindelint

    original = lindelint.Interpolator
    engines = []

    def record_engine(*args, **kwargs):
        engines.append(kwargs["engine"])
        return original(*args, **kwargs)

    monkeypatch.setattr(lindelint, "Interpolator", record_engine)
    source = msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"]
    anm = AnisotropicNetworkModel(
        source, selection='atom_type != "H"', cutoff="all", pbc=False, engine=engine
    )
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        first = anm.trajectory_along_mode(amplitude="2 angstroms", oscillation_steps=8)
    with puw.context(standard_units=["nm", "ns", "kcal/mol"]):
        second = anm.trajectory_along_mode(amplitude="0.2 nm", oscillation_steps=8)
    first_coords = puw.get_value(msm.get(first, coordinates=True), to_unit="nm")
    second_coords = puw.get_value(msm.get(second, coordinates=True), to_unit="nm")
    np.testing.assert_allclose(first_coords, second_coords, atol=1e-12)
    displacement = first_coords[2] - first_coords[0]
    np.testing.assert_allclose(np.linalg.norm(displacement, axis=1).max(), 0.2)
    assert engines == ["vectorized", "vectorized"]


def test_trajectory_on_three_modeled_atoms_needs_no_interpolator(monkeypatch):
    from molsysmt.native import MolSys, Structures

    coordinates = np.array([[[0, 0, 0], [1, 0, 0], [0, 1, 0]]], dtype=float)
    source = MolSys(n_atoms=3)
    source.structures = Structures(coordinates=puw.quantity(coordinates, "nm"))
    anm = AnisotropicNetworkModel(source, selection="all", cutoff="all", pbc=False)

    def unexpected(*args, **kwargs):
        pytest.fail("The output contains only modeled atoms.")

    monkeypatch.setattr(interpolation, "interpolate_displacements", unexpected)
    result = anm.trajectory_along_mode(amplitude="0.2 nm", oscillation_steps=4)
    result_coords = puw.get_value(msm.get(result, coordinates=True), to_unit="nm")
    direction = anm.get_modes()[0]
    expected = direction * (0.2 / np.linalg.norm(direction, axis=1).max())
    np.testing.assert_allclose(
        result_coords[1] - result_coords[0], expected, atol=1e-15
    )
