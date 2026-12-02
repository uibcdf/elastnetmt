"""Physically calibrated frequencies for Cartesian elastic networks."""

from dataclasses import dataclass

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.archive import NumericResultArchive, atom_axis
from ._private.arguments import invalid, mechanical_quantity, nodal_molar_masses
from ._private.engines import diagonalize_rust
from ._private.spectral import validate_spectrum
from ._pyunitwizard import puw
from .model.anisotropic_network_model import AnisotropicNetworkModel


@dataclass(frozen=True)
class VibrationalModes(NumericResultArchive):
    """Positive frequencies, node-ordered modes and the explicit calibration."""

    atom_indices: np.ndarray
    masses_g_mol: np.ndarray
    stiffness_kj_mol_nm2: float
    frequencies_hz: np.ndarray
    mass_normalized_modes: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.vibrational_modes@1"
    _units = {"masses": "g/mol", "stiffness": "kJ/mol/nm**2", "frequency": "Hz"}

    def _check_archive(self):
        atoms = atom_axis(self.atom_indices, np.iinfo(np.int64).max)
        hz = self.frequencies_hz
        if (
            hz.ndim != 1
            or not 0 < hz.size <= 3 * len(atoms)
            or np.any(hz <= 0)
            or np.any(np.diff(hz) < 0)
            or self.stiffness_kj_mol_nm2 <= 0
            or self.masses_g_mol.shape != atoms.shape
            or np.any(self.masses_g_mol <= 0)
            or self.mass_normalized_modes.shape != (3 * len(atoms), hz.size)
        ):
            invalid(
                "path",
                "positive calibrated frequencies and masses on the recorded atom axis",
            )

    @property
    def frequencies(self):
        """Ordinary frequencies in Hz."""
        return puw.quantity(self.frequencies_hz, "Hz")


def _frequencies_hz(values, stiffness):
    conversion = puw.get_value(puw.quantity(1, "kJ/g/nm**2"), to_unit="1/s**2")
    with np.errstate(over="ignore", under="ignore"):
        hz = np.sqrt(values * stiffness * conversion) / (2 * np.pi)
    if not np.isfinite(hz).all() or np.any(hz <= 0):
        invalid(
            "spring_constant",
            "a stiffness and mass scale giving finite positive frequencies",
        )
    return hz


@signal(tags=["enm", "spectral", "calibration"])
@arg_digest()
def vibrational_modes(
    model, masses, spring_constant, *, n_modes="all", skip_digestion=False
):
    """Solve the mass-weighted spectrum of a calibrated Cartesian ANM.

    Supply one molar mass in g/mol or a particle mass in dalton per ordered
    model node and a spring constant in kJ/mol/nm². Modes are columns whose
    mass-weighted inner product in the recorded g/mol scale is the identity.
    """
    if not isinstance(model, AnisotropicNetworkModel):
        invalid("model", "a Cartesian anisotropic network")
    model._require_stiffness_scale()
    mass = nodal_molar_masses(masses, model.n_nodes)
    stiffness = mechanical_quantity(spring_constant, "spring_constant", "kJ/mol/nm**2")
    inverse_roots = np.repeat(1 / np.sqrt(mass), 3)
    hessian = model.get_force_constant_matrix()
    values, vectors = diagonalize_rust(inverse_roots[:, None] * hessian * inverse_roots)
    fixed = model._network.periodic or model._fixed_orientation
    values, vectors = validate_spectrum(
        values,
        vectors,
        expected_zero_modes=3 if fixed else 6,
        allow_extra_zero_modes=fixed,
        model="mass-weighted ANM",
    )
    positive = np.flatnonzero(values > 0)
    if n_modes != "all" and n_modes is not None:
        if n_modes > len(positive):
            invalid("n_modes", f"at most {len(positive)} positive vibrational modes")
        positive = positive[:n_modes]
    hz = _frequencies_hz(values[positive], stiffness)
    return VibrationalModes(
        model.atom_indices.copy(),
        mass.astype(float, copy=True),
        stiffness,
        hz,
        inverse_roots[:, None] * vectors[:, positive],
        {
            "source_structure_index": model._input_structure_index,
            "mass_unit": "g/mol",
            "stiffness_unit": "kJ/mol/nm**2",
            "frequency_unit": "Hz",
            "model": model._model_metadata(),
            "solver": "Faer",
            "n_rigid_modes": int(np.count_nonzero(values == 0)),
        },
        model._credit("vibrational_modes", "VSA"),
    )
