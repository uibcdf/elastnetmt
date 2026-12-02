"""Consume and replay a prepared explicit membrane environment."""

from copy import deepcopy
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from molsysmt.native import MolSys
from smonitor import signal

from ._ackredit import record
from ._private.archive import read_snapshot_archive, write_snapshot_archive
from ._private.arguments import QuantityArgumentError, invalid
from ._private.network_analysis import coordinate_digest
from ._pyunitwizard import puw
from .variants import explicit_environment


@dataclass(frozen=True)
class PreparedMembrane:
    """Oriented environment sites on a complete MolSysMT molecular system."""

    molecular_system: object
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.prepared_membrane@1"

    @classmethod
    @dep_digest("membranemt")
    def from_lattice(cls, lattice):
        """Prepare the sites of a MembraneMT lattice, carrying its recipe and credit."""
        from membranemt import MembraneLattice

        if not isinstance(lattice, MembraneLattice):
            invalid("lattice", "a MembraneMT MembraneLattice")
        prepared = prepared_membrane(
            lattice.molecular_system,
            basis=lattice.basis,
            center=lattice.center,
            lattice_parameters=deepcopy(lattice.parameters),
        )
        return cls(
            prepared.molecular_system,
            prepared.parameters,
            {
                **prepared.attribution,
                "lattice_preparation": deepcopy(lattice.attribution),
            },
        )

    def _validate(self, argument):
        parameters = self.parameters
        center = parameters.get("center", {})
        basis = np.asarray(parameters.get("basis_xyz"))
        if (
            not isinstance(center, dict)
            or center.get("unit") != "nm"
            or not isinstance(center.get("value"), list)
            or len(center["value"]) != 3
            or not all(
                type(x) in (int, float) and np.isfinite(x) for x in center["value"]
            )
            or basis.shape != (3, 3)
            or basis.dtype.kind not in "iuf"
            or not np.allclose(basis @ basis.T, np.eye(3), atol=1e-10, rtol=0)
            or not np.isclose(np.linalg.det(basis), 1, atol=1e-10, rtol=0)
            or not isinstance(parameters.get("lattice"), dict)
            or msm.get(self.molecular_system, n_structures=True) != 1
        ):
            invalid(
                argument,
                "one prepared structure and a right-handed membrane basis with a center in nm",
            )
        coordinates = msm.get(self.molecular_system, coordinates=True)
        if coordinates is None or coordinate_digest(
            puw.get_value(coordinates, to_unit="nm")
        ) != parameters.get("coordinate_digest_nm"):
            invalid(
                argument, "prepared coordinates matching the recorded membrane lattice"
            )

    def save(self, path):
        """Save the oriented structure and construction metadata for exact replay."""
        self._validate("membrane")
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": self._schema,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
        )

    @classmethod
    def load(cls, path):
        """Restore the oriented MolSysMT sites and their original recipe."""
        system, _, metadata = read_snapshot_archive(
            path, {cls._schema: ()}, cls._schema
        )
        result = cls(system, metadata["parameters"], metadata["attribution"])
        result._validate("path")
        return result


@signal(tags=["enm", "membrane"])
@arg_digest()
def prepared_membrane(environment, *, basis, center, lattice_parameters=None):
    """Record a prepared membrane lattice in the reference molecule's coordinates.

    Basis rows are the two oriented in-plane axes followed by the normal.
    Center is a three-vector length. The molecular system contains the actual
    sites to use. Record the provider, geometry and exclusion rules in
    lattice_parameters to preserve how those sites were prepared.
    """
    system = msm.convert(environment, to_form="molsysmt.MolSys")
    try:
        center_nm = np.asarray(
            puw.get_value(puw.ensure_quantity(center, standardized=False), to_unit="nm")
        )
    except (QuantityArgumentError, TypeError, ValueError):
        invalid("center", "an xyz vector of lengths")
    if lattice_parameters is not None and not isinstance(lattice_parameters, dict):
        invalid(
            "lattice_parameters", "a mapping with the provider's construction metadata"
        )
    coordinates = msm.get(system, coordinates=True)
    if coordinates is None:
        invalid("environment", "prepared membrane coordinates")
    points = puw.get_value(coordinates, to_unit="nm")
    if not np.isfinite(points).all() or not points.size:
        invalid("environment", "one or more finite prepared membrane sites")
    parameters = {
        "center": {"value": center_nm.tolist(), "unit": "nm"},
        "basis_xyz": np.asarray(basis).tolist(),
        "lattice": dict(lattice_parameters or {}),
        "coordinate_digest_nm": coordinate_digest(points),
    }
    result = PreparedMembrane(system, parameters, {})
    result._validate("environment")
    return PreparedMembrane(
        system, parameters, record("prepared_membrane", [f"molsysmt:{msm.__version__}"])
    )


@signal(tags=["enm", "membrane"])
@arg_digest()
def explicit_membrane(
    model,
    membrane,
    *,
    masses=None,
    retain_environment=False,
    environment_motion="relaxed",
):
    """Couple a prepared lattice to an isolated ANM or GNM and reduce it.

    When the model has an assigned chemical state, represent a geometry-only
    lattice as independent sites for the MolSysMT merge. A lattice with its
    own topology retains it.
    """
    if not isinstance(membrane, PreparedMembrane):
        invalid(
            "membrane", "a PreparedMembrane on the same coordinate system as the model"
        )
    membrane._validate("membrane")
    environment = membrane.molecular_system
    reference = getattr(model, "molecular_system", None)
    if (
        msm.get(environment, n_chemical_states=True) is None
        and msm.get(environment, n_groups=True) == 0
        and reference is not None
        and msm.get(reference, n_chemical_states=True) == 1
    ):
        sites = MolSys(n_atoms=msm.get(environment, n_atoms=True))
        geometry = msm.convert(environment, to_form="molsysmt.Structures")
        msm.append_structures(sites, geometry, in_place=True)
        environment = sites
    reduced = explicit_environment(
        model,
        environment,
        masses=masses,
        retain_environment=retain_environment,
        environment_motion=environment_motion,
        skip_digestion=True,
    )
    reduced.membrane = membrane
    reduced._source_methods = (
        *reduced._source_methods,
        "explicit_membrane",
        f"molsysmt:{msm.__version__}",
    )
    reduced._credit("explicit_membrane")
    return reduced
