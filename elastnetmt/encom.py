"""ENCoM Hessians for prepared, atom-mapped contact coefficients."""

from dataclasses import dataclass
from itertools import combinations

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from pyunitwizard._private.exceptions import ArgumentError as QuantityArgumentError
from smonitor import signal

from ._ackredit import record
from ._private.arguments import integer, invalid
from ._private.network_analysis import coordinate_digest
from ._pyunitwizard import puw
from .springs import _peptide_group_links, _TopologySpringWeights, scalar
from .variants import GeneralizedAnisotropicNetworkModel, HarmonicTerm


@signal(tags=["enm", "encom", "surface"])
@arg_digest()
def encom_contact_coefficients(
    molecular_system,
    *,
    source_atoms,
    contact_pairs,
    contact_areas,
    atom_classes,
    interaction_matrix=None,
    skip_digestion=False,
):
    """Aggregate prepared directed atomic surfaces into the ENCoM B matrix.

    Source atoms index the Cα nodes in output order. Each ordered pair of
    original atom indices occurs at most once. When both directions exist
    their weighted areas add, as in NRGTEN. Areas require units, while the
    returned B matrix uses their numeric values in square ångströms. Atom
    classes are per source atom, using Sobolev's categories 1–8. Use 0 for
    atoms outside the modeled interactions. The optional 8×8 matrix replaces
    the default NRGTEN scale of 3 for favorable and 1 for other interactions.
    """
    groups = msm.get(molecular_system, element="atom", group_index=True)
    if groups is None:
        invalid("molecular_system", "source group indices for atomic contact endpoints")
    groups = np.asarray(groups)
    atoms = np.asarray(source_atoms)
    try:
        pairs = np.asarray(contact_pairs)
    except (TypeError, ValueError):
        invalid("contact_pairs", "a rectangular array of directed atom index pairs")
    classes = np.asarray(atom_classes)
    if (
        atoms.ndim != 1
        or not atoms.size
        or atoms.dtype.kind not in "iu"
        or np.any(atoms < 0)
        or np.any(atoms >= len(groups))
        or len(np.unique(groups[atoms])) != len(atoms)
    ):
        invalid("source_atoms", "one ordered node atom per modeled residue")
    if (
        pairs.ndim != 2
        or pairs.shape[1] != 2
        or pairs.dtype.kind not in "iu"
        or np.any(pairs < 0)
        or np.any(pairs >= len(groups))
        or np.any(pairs[:, 0] == pairs[:, 1])
        or len(np.unique(pairs, axis=0)) != len(pairs)
    ):
        invalid(
            "contact_pairs",
            "distinct directed source atom pairs within the molecular system",
        )
    if (
        classes.shape != groups.shape
        or classes.dtype.kind not in "iu"
        or np.any(classes < 0)
        or np.any(classes > 8)
    ):
        invalid("atom_classes", "one integer from 0 to 8 per source atom")
    try:
        area_quantity = puw.ensure_quantity(contact_areas, dimensionality={"[L]": 2})
        areas = np.asarray(puw.get_value(area_quantity, to_unit="angstrom**2"))
    except (QuantityArgumentError, ValueError, TypeError):
        invalid("contact_areas", "an area quantity with one value per directed contact")
    if (
        areas.shape != (len(pairs),)
        or areas.dtype.kind not in "iuf"
        or not np.isfinite(areas).all()
        or np.any(areas < 0)
    ):
        invalid("contact_areas", "one finite nonnegative area per directed contact")
    if interaction_matrix is None:
        matrix = np.full((8, 8), 3.0)
        unfavorable = (
            np.array(
                [(1, 4), (2, 2), (2, 4), (2, 8), (3, 3), (3, 4), (3, 7), (7, 7), (8, 8)]
            )
            - 1
        )
        i, j = unfavorable.T
        matrix[i, j] = matrix[j, i] = 1.0
    else:
        matrix = np.asarray(interaction_matrix)
        if (
            matrix.shape != (8, 8)
            or matrix.dtype.kind not in "iuf"
            or not np.isfinite(matrix).all()
            or np.any(matrix < 0)
        ):
            invalid(
                "interaction_matrix",
                "an 8 by 8 array of finite nonnegative class weights",
            )

    lookup = {group: node for node, group in enumerate(groups[atoms])}
    positions = np.asarray([lookup.get(group, -1) for group in groups])
    i, j = positions[pairs].T
    active = (i >= 0) & (j >= 0) & (i != j) & (areas > 0)
    types = classes[pairs[active]]
    if np.any(types == 0):
        invalid(
            "atom_classes", "a class from 1 to 8 on both ends of each modeled contact"
        )
    with np.errstate(over="ignore"):
        weights = areas[active] * matrix[types[:, 0] - 1, types[:, 1] - 1]
        beta = np.zeros((len(atoms), len(atoms)))
        np.add.at(beta, (i[active], j[active]), weights)
        beta = beta + beta.T
    if not np.isfinite(beta).all():
        invalid("contact_areas", "contact areas and weights with finite residue sums")
    record(
        "encom_contact_coefficients",
        ["ENCoM", "nrgten_reference", f"molsysmt:{msm.__version__}"],
    )
    return beta


@dataclass(frozen=True)
class ENCoMParameters:
    """Coefficients in the NRGTEN ångström convention at the reference minimum.

    The default effective torsion coefficient includes the first and third
    cosine harmonics in the local curvature. ``long_range_level`` excludes
    pairs sharing a bond (1), angle (2), or torsion (3) from the V4 term.
    """

    bond_scale: float = 1000.0
    angle_scale: float = 10000.0
    torsion_scale: float = 27500.0
    nonbonded_floor: float = 0.01
    distance_power: float = 4.0
    long_range_level: int = 3


class PreparedENCoM(GeneralizedAnisotropicNetworkModel):
    """Protein Cα ENCoM at a reference with externally prepared contact coefficients.

    ``contact_coefficients`` is the symmetric, nonnegative B matrix on
    ``source_atoms`` in model-node order. Each B entry is a sum of
    type-weighted atomic contact areas expressed numerically in square
    ångströms. ``surface_method`` records the preparation and convention.
    Use MolSysMT-assigned peptide bonds for local terms on the selected Cα
    nodes. The force-constant matrix is the Hessian in nanometer coordinates
    of the same numerical energy expressed using NRGTEN's ångström scales.
    """

    @arg_digest()
    def __init__(
        self,
        molecular_system,
        *,
        source_atoms,
        contact_coefficients,
        surface_method,
        selection='atom_name=="CA"',
        structure_index=0,
        encom_parameters=None,
        engine="auto",
    ):
        self._coefficient_atoms = np.asarray(source_atoms)
        try:
            matrix = np.asarray(contact_coefficients)
        except (TypeError, ValueError):
            invalid("contact_coefficients", "a rectangular B matrix on source_atoms")
        if (
            self._coefficient_atoms.ndim != 1
            or self._coefficient_atoms.dtype.kind not in "iu"
            or matrix.shape != (len(self._coefficient_atoms),) * 2
            or matrix.dtype.kind not in "iuf"
            or not np.isfinite(matrix).all()
            or np.any(matrix < 0)
            or np.any(np.diag(matrix))
            or not np.array_equal(matrix, matrix.T)
        ):
            invalid(
                "contact_coefficients",
                "a finite symmetric nonnegative B matrix with zero diagonal on source_atoms",
            )
        self._coefficient_atoms = self._coefficient_atoms.copy()
        self._coefficients = matrix.astype(float, copy=True)
        self._surface_method = surface_method
        self._reference_digest = None
        configuration = (
            ENCoMParameters() if encom_parameters is None else encom_parameters
        )
        if not isinstance(configuration, ENCoMParameters):
            invalid("encom_parameters", "an ENCoMParameters configuration")
        self._parameters = {
            name: scalar(getattr(configuration, name), name)
            for name in (
                "bond_scale",
                "angle_scale",
                "torsion_scale",
                "nonbonded_floor",
                "distance_power",
            )
        }
        self._level = integer(configuration.long_range_level, "long_range_level", 0)
        if self._level > 3 or min(self._parameters.values()) <= 0:
            invalid(
                "encom_parameters",
                "positive scales and distance power with a long-range exclusion level from 0 to 3",
            )
        super().__init__(
            molecular_system,
            selection=selection,
            structure_index=structure_index,
            pbc=False,
            cutoff="all",
            terms=(),
            engine=engine,
        )

    def _set_contacts(self, prepared):
        if self._reference_digest is not None:
            digest = self._coordinate_digest()
            if (
                digest != self._reference_digest
                or not np.array_equal(prepared.atom_indices, self._coefficient_atoms)
                or not isinstance(prepared.cutoff, str)
            ):
                invalid(
                    "contact_coefficients",
                    "a new contact preparation when geometry, selection, or the all-pairs cutoff changes",
                )
            super()._set_contacts(prepared)
            return

        atoms = prepared.atom_indices
        if not np.array_equal(atoms, self._coefficient_atoms):
            invalid(
                "source_atoms",
                "the exact ordered atom indices of the selected Cα nodes",
            )
        names, kinds = msm.get(
            self.molecular_system,
            element="atom",
            selection=atoms,
            atom_name=True,
            group_type=True,
        )
        groups, links = _peptide_group_links(self.molecular_system, "model")
        if (
            names is None
            or kinds is None
            or np.any(np.asarray(names) != "CA")
            or np.any(np.asarray(kinds) != "amino acid")
            or len(np.unique(groups[atoms])) != len(atoms)
        ):
            invalid("selection", "one Cα per modeled residue")
        axis = {int(group): i for i, group in enumerate(groups[atoms])}
        paths = [
            tuple(axis[int(group)] for group in pair)
            for pair in links
            if all(int(group) in axis for group in pair)
        ]
        if not paths:
            invalid(
                "selection",
                "at least one MolSysMT-assigned peptide link between modeled residues",
            )
        next_nodes = {}
        for i, j in paths:
            next_nodes.setdefault(i, []).append(j)
        bonds = np.zeros((len(atoms), len(atoms)), dtype=bool)
        excluded = bonds.copy()
        for i, j in paths:
            bonds[i, j] = bonds[j, i] = True
        terms = []
        for order, kind, scale in (
            (1, None, None),
            (2, "angle", "angle_scale"),
            (3, "torsion", "torsion_scale"),
        ):
            if kind is not None:
                terms.extend(
                    HarmonicTerm(kind, path, 2 * self._parameters[scale], backbone=True)
                    for path in paths
                )
            if self._level >= order:
                for path in paths:
                    for i, j in combinations(path, 2):
                        excluded[i, j] = excluded[j, i] = True
            paths = [
                (*path, j)
                for path in paths
                for j in next_nodes.get(path[-1], ())
                if j not in path
            ]
        self.terms = tuple(terms)
        positions = np.full(len(groups), -1, dtype=int)
        positions[atoms] = np.arange(len(atoms))
        digest = self._coordinate_digest()
        self.spring = _ENCoMSprings(
            atom_groups=positions,
            parameters={
                "kind": "prepared_encom",
                "surface_method": self._surface_method,
                "contact_coefficients_digest": coordinate_digest(self._coefficients),
                "contact_structure_digest_nm": digest,
                "convention": "NRGTEN scales in angstrom; Hessian in nm coordinates",
                "long_range_level": self._level,
                **self._parameters,
            },
            methods=("ENCoM", "nrgten_reference", f"molsysmt:{msm.__version__}"),
            bonds=bonds,
            excluded=excluded,
            coefficients=self._coefficients,
            bond_scale=self._parameters["bond_scale"],
            nonbonded_floor=self._parameters["nonbonded_floor"],
            distance_power=self._parameters["distance_power"],
        )
        super()._set_contacts(prepared)
        self._reference_digest = digest

    def _coordinate_digest(self):
        return coordinate_digest(
            puw.get_value(
                msm.get(self.molecular_system, coordinates=True)[0], to_unit="nm"
            )
        )


@dataclass(frozen=True, kw_only=True)
class _ENCoMSprings(_TopologySpringWeights):
    bonds: np.ndarray
    excluded: np.ndarray
    coefficients: np.ndarray
    bond_scale: float
    nonbonded_floor: float
    distance_power: float

    def weights(self, distances, atom_pairs):
        i, j = self.atom_groups[atom_pairs].T
        weights = 200 * self.bond_scale * self.bonds[i, j]
        long_range = ~self.excluded[i, j]
        with np.errstate(over="ignore", under="ignore", divide="ignore"):
            weights[long_range] += (
                12000
                * (
                    self.nonbonded_floor
                    + self.coefficients[i[long_range], j[long_range]]
                )
                / (10 * distances[long_range]) ** (self.distance_power - 2)
            )
        return weights
