"""Internal-coordinate elastic modes and covalent finite displacements."""

from dataclasses import dataclass, replace
from hashlib import sha256

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.archive import (
    NumericResultArchive,
    _chemical_states,
    atom_axis,
    read_snapshot_archive,
    write_snapshot_archive,
)
from ._private.arguments import (
    QuantityArgumentError,
    invalid,
    mechanical_quantity,
    nodal_molar_masses,
)
from ._private.engines import diagonalize_rust
from ._private.network_analysis import coordinate_digest
from ._private.spectral import validate_spectrum
from ._pyunitwizard import puw
from .dynamics import _trajectory
from .model.anisotropic_network_model import AnisotropicNetworkModel
from .vibrations import _frequencies_hz

_SAMPLE_SCHEMA = "elastnetmt.torsional_samples@1"
_SAMPLE_FIELDS = (
    "atom_indices",
    "dihedral_quartets",
    "mode_amplitudes_nm",
    "requested_angles_rad",
    "realized_angles_rad",
    "nodal_rms_nm",
    "tangent_rms_error_nm",
)


@dataclass(frozen=True)
class TorsionalModes(NumericResultArchive):
    """Reference torsions, projected operator and paired internal/Cartesian modes."""

    atom_indices: np.ndarray
    dihedral_quartets: np.ndarray
    reference_angles_rad: np.ndarray
    jacobian_nm_per_rad: np.ndarray
    projected_hessian: np.ndarray
    eigenvalues: np.ndarray
    angular_modes_rad_per_nm: np.ndarray
    cartesian_modes: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.torsional_modes@1"
    _units = {
        "coordinates": "nm",
        "angles": "radian",
        "angular_modes": "radian/nm",
        "jacobian": "nm/radian",
    }

    def _check_archive(self):
        count = self.parameters.get("source_n_atoms")
        if type(count) is not int or count < 1:
            invalid("path", "the recorded source atom count")
        atoms = atom_axis(self.atom_indices, count)
        quartets = self.dihedral_quartets
        values = self.eigenvalues
        if (
            quartets.ndim != 2
            or quartets.shape[1] != 4
            or not len(quartets)
            or quartets.dtype.kind not in "iu"
            or np.any(quartets >= count)
            or np.any(quartets < 0)
            or np.any(np.diff(np.sort(quartets, axis=1), axis=1) == 0)
            or values.ndim != 1
            or not 0 < values.size <= len(quartets)
            or np.any(values <= 0)
            or np.any(np.diff(values) < 0)
            or self.reference_angles_rad.shape != (len(quartets),)
            or self.jacobian_nm_per_rad.shape != (3 * len(atoms), len(quartets))
            or self.projected_hessian.shape != (len(quartets), len(quartets))
            or self.angular_modes_rad_per_nm.shape != (len(quartets), values.size)
            or self.cartesian_modes.shape != (3 * len(atoms), values.size)
            or type(self.parameters.get("chemical_state_index")) is not int
            or type(self.parameters.get("common_stiffness_scale")) is not bool
            or not all(
                isinstance(self.parameters.get(key), str)
                and len(self.parameters[key]) == 64
                for key in ("coordinate_digest_nm", "covalent_bonds_sha256")
            )
        ):
            invalid(
                "path",
                "torsional modes on the recorded covalent, angular and Cartesian axes",
            )
        masses = self.parameters.get("relative_nodal_masses")
        if masses is not None:
            masses = np.asarray(masses)
            mean = self.parameters.get("mean_mass_g_mol")
            if (
                masses.shape != atoms.shape
                or masses.dtype.kind not in "iuf"
                or not np.isfinite(masses).all()
                or np.any(masses <= 0)
                or not isinstance(mean, (int, float))
                or not np.isfinite(mean)
                or mean <= 0
            ):
                invalid(
                    "path",
                    "positive nodal masses and mass scale on the recorded atom axis",
                )

    @property
    def torsional_metric(self):
        """Return the projected Cartesian or relative mass metric in nm²/rad²."""
        from . import _rust

        moment = self.jacobian_nm_per_rad.T
        masses = self.parameters.get("relative_nodal_masses")
        if masses is not None:
            moment = moment * np.repeat(np.sqrt(masses), 3)
        return _rust.covariance(moment, moment)

    @arg_digest()
    def frequencies(self, spring_constant):
        """Return frequencies in Hz after calibrating the ANM spring scale."""
        if self.parameters.get("common_stiffness_scale") is not True:
            invalid("model", "a common physical stiffness scale for all harmonic terms")
        scale = self.parameters.get("mean_mass_g_mol")
        if scale is None:
            invalid("masses", "explicit masses supplied when solving torsional_modes")
        stiffness = mechanical_quantity(
            spring_constant, "spring_constant", "kJ/mol/nm**2"
        )
        return puw.quantity(_frequencies_hz(self.eigenvalues / scale, stiffness), "Hz")


@dataclass(frozen=True)
class TorsionalSamples:
    """Molecular structures and achieved displacement on the modeled atom axis."""

    molecular_system: object
    atom_indices: np.ndarray
    dihedral_quartets: np.ndarray
    mode_amplitudes_nm: np.ndarray
    requested_angles_rad: np.ndarray
    realized_angles_rad: np.ndarray
    nodal_rms_nm: np.ndarray
    tangent_rms_error_nm: np.ndarray
    parameters: dict
    attribution: dict

    @property
    def structure_indices(self):
        """Zero-based structure indices in the supplied coefficient order."""
        return np.arange(len(self.mode_amplitudes_nm))

    def save(self, path):
        """Save finite structures with their H5MSM topology and numerical axes."""
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": _SAMPLE_SCHEMA,
                "unit": "nm",
                "angle_unit": "radian",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _SAMPLE_FIELDS},
        )

    @classmethod
    def load(cls, path):
        """Reopen a finite torsional sample without rebuilding its model."""
        system, arrays, metadata = read_snapshot_archive(
            path, _SAMPLE_SCHEMA, _SAMPLE_FIELDS, unit="nm"
        )
        atom_axis(arrays["atom_indices"], msm.get(system, n_atoms=True))
        parameters = metadata["parameters"]
        state, bonds, bond_digest = _covalent_state(
            system, legacy_single_state="chemical_state_index" not in parameters
        )
        quartets = _dihedral_axis(system, arrays["dihedral_quartets"], bonds)
        if (
            parameters.get("chemical_state_index", state) != state
            or parameters.get("covalent_bonds_sha256", bond_digest) != bond_digest
        ):
            invalid("path", "the recorded covalent state on the stored structures")
        for quartet in quartets:
            _moving_block(system, quartet, state)
        count = msm.get(system, n_structures=True)
        coefficients = arrays["mode_amplitudes_nm"]
        if (
            metadata.get("angle_unit") != "radian"
            or not count
            or coefficients.ndim != 2
            or coefficients.shape[0] != count
            or not coefficients.shape[1]
            or any(
                arrays[name].shape != (count, len(quartets))
                for name in _SAMPLE_FIELDS[3:5]
            )
            or any(
                arrays[name].shape != (count,) or np.any(arrays[name] < 0)
                for name in _SAMPLE_FIELDS[5:]
            )
            or any(
                arrays[name].dtype.kind != "f" or not np.isfinite(arrays[name]).all()
                for name in _SAMPLE_FIELDS[2:]
            )
        ):
            invalid(
                "path", "torsional sample arrays on the stored structure and atom axes"
            )
        angle_limit = parameters.get("max_torsion_change_rad")
        if angle_limit is not None:
            origin = parameters.get("reference_angles_rad")
            if (
                type(angle_limit) is not float
                or not 0 < angle_limit < np.pi
                or not isinstance(origin, list)
                or len(origin) != len(quartets)
                or any(
                    type(value) is not float or not np.isfinite(value)
                    for value in origin
                )
                or not np.allclose(
                    np.max(np.abs(arrays["requested_angles_rad"] - origin), axis=1),
                    angle_limit,
                    rtol=1e-12,
                    atol=1e-14,
                )
            ):
                invalid("path", "the recorded finite torsion change for each draw")
        return cls(
            system,
            **arrays,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )


def _covalent_state(system, *, legacy_single_state=False):
    states = set(_chemical_states(system, msm.get(system, n_structures=True)))
    if (
        legacy_single_state
        and states == {None}
        and msm.get(system, n_chemical_states=True) == 1
    ):
        states = {int(msm.get(system, reference_chemical_state_index=True))}
    if len(states) != 1 or None in states:
        invalid(
            "molecular_system", "one assigned chemical state on the selected structures"
        )
    (state,) = states
    pairs = msm.get(
        system, element="atom", chemical_state=state, inner_bonded_atom_pairs=True
    )
    if pairs is None or not len(pairs):
        invalid("model", "assigned covalent bonds in the structure's chemical state")
    bonds = {tuple(pair) for pair in np.sort(pairs, axis=1)}
    digest = sha256(np.asarray(sorted(bonds), dtype="<i8").tobytes()).hexdigest()
    return state, bonds, digest


def _dihedral_axis(system, quartets, bonds):
    try:
        quartets = np.atleast_2d(quartets)
    except (TypeError, ValueError):
        invalid("dihedral_quartets", "a rectangular array of source atom quartets")
    count = msm.get(system, n_atoms=True)
    if (
        quartets.ndim != 2
        or quartets.shape[1] != 4
        or not len(quartets)
        or quartets.dtype.kind not in "iu"
        or np.any(quartets >= count)
        or np.any(quartets < 0)
        or np.any(np.diff(np.sort(quartets), axis=1) == 0)
    ):
        invalid("dihedral_quartets", "rows of four distinct source atom indices")
    edges = np.sort(np.stack((quartets[:, :-1], quartets[:, 1:]), axis=-1), axis=-1)
    if not all(tuple(edge) in bonds for edge in edges.reshape(-1, 2)):
        invalid("dihedral_quartets", "covalently bonded quartets")
    if len(np.unique(edges[:, 1], axis=0)) != len(quartets):
        invalid("dihedral_quartets", "one quartet per distinct rotation axis")
    return quartets.astype(np.int64, copy=True)


def _moving_block(system, quartet, state):
    first, start, end, last = quartet
    labels = msm.chemical_states.get_covalent_blocks(
        system,
        remove_bonds=[start, end],
        chemical_state=state,
        output_type="numpy.ndarray",
    )
    moving = labels == labels[last]
    if moving[first] or moving[start] or not moving[end]:
        invalid(
            "dihedral_quartets",
            "acyclic rotation bonds with the two sides in distinct covalent blocks",
        )
    return np.flatnonzero(moving)


def _angles(system, quartets):
    return puw.get_value(
        msm.structure.get_dihedral_angles(
            system, dihedral_quartets=quartets, pbc=False
        ),
        to_unit="radian",
    )


def _rigid_basis(xyz, weights):
    offset = xyz - np.average(xyz, axis=0, weights=weights)
    tangents = np.column_stack(
        (
            np.tile(np.eye(3), (len(xyz), 1)),
            np.cross(np.eye(3)[:, None, :], offset).reshape(3, -1).T,
        )
    )
    roots = np.repeat(np.sqrt(weights), 3)
    rigid, values, _ = np.linalg.svd(roots[:, None] * tangents, full_matrices=False)
    if values[-1] <= values[0] * np.finfo(float).eps * max(tangents.shape):
        invalid("model", "noncollinear modeled atoms for removing rigid motion")
    return rigid, roots, offset


@signal(tags=["enm", "torsion", "spectral"])
@arg_digest()
def torsional_modes(
    model, dihedral_quartets, *, n_modes="all", masses=None, skip_digestion=False
):
    """Project a Cartesian ANM onto independently rotatable covalent torsions.

    Quartets index the source molecular system. Central bonds must break the
    covalent graph into two blocks. MolSysMT supplies those blocks and the
    reference angles. Supply one physical mass per model node in dalton or
    g/mol to solve with the kinetic metric. Both the internal projection and
    removal of rigid translations and rotations then use masses divided by
    their mean. The default uses the Euclidean metric on modeled atoms.
    """
    from . import _rust

    if (
        not isinstance(model, AnisotropicNetworkModel)
        or model._network.periodic
        or model._fixed_orientation
    ):
        invalid("model", "an isolated Cartesian ANM with a free rigid orientation")
    system = model.molecular_system
    state, bonds, bond_digest = _covalent_state(system)
    quartets = _dihedral_axis(system, dihedral_quartets, bonds)
    angles = _angles(system, quartets)[0]
    if not np.isfinite(angles).all():
        invalid("dihedral_quartets", "well-defined reference angles")
    xyz = model._coordinates()
    coords = puw.get_value(msm.get(system, coordinates=True)[0], to_unit="nm")
    weights = np.ones(model.n_nodes)
    mass_metadata = {}
    if masses is not None:
        molar_masses = nodal_molar_masses(masses, model.n_nodes)
        weights = molar_masses / molar_masses.max()
        mean = weights.mean()
        weights /= mean
        if not np.all(weights > 0):
            invalid("masses", "a finite positive relative mass for every model node")
        mass_metadata = {
            "relative_nodal_masses": weights.tolist(),
            "mean_mass_g_mol": float(mean * molar_masses.max()),
        }
    rigid, roots, offset = _rigid_basis(xyz, weights)
    jacobian = np.zeros((3 * model.n_nodes, len(quartets)))
    axes = msm.structure.get_vectors(
        system,
        selection=quartets[:, 1:3],
        pairs=True,
        structure_indices=0,
        pbc=False,
        output_type="dictionary",
    )["directions"][0]
    if not np.isfinite(axes).all():
        invalid("dihedral_quartets", "well-defined reference angles")
    for index, (quartet, axis) in enumerate(zip(quartets, axes, strict=True)):
        local = np.isin(model.atom_indices, _moving_block(system, quartet, state))
        field = np.zeros_like(xyz)
        field[local] = np.cross(axis, xyz[local] - coords[quartet[2]])
        derivative = roots * field.ravel()
        jacobian[:, index] = derivative - rigid @ (rigid.T @ derivative)
    basis, values, right = np.linalg.svd(jacobian, full_matrices=False)
    keep = values > np.finfo(float).eps * max(jacobian.shape) * max(
        values[0], np.linalg.norm(offset)
    )
    rank = int(keep.sum())
    if rank == 0:
        invalid(
            "dihedral_quartets",
            "at least one torsion that moves the modeled atoms internally",
        )
    if n_modes != "all" and n_modes > rank:
        invalid("n_modes", f"at most {rank} independent torsional modes")
    count = rank if n_modes == "all" else n_modes
    jacobian = jacobian / roots[:, None]
    basis = basis[:, keep] / roots[:, None]
    hessian = model.get_force_constant_matrix()
    values_out, vectors = diagonalize_rust(_rust.project(hessian, basis))
    values_out, vectors = validate_spectrum(
        values_out, vectors, expected_zero_modes=0, model="torsional ANM"
    )
    vectors = vectors[:, :count]
    angular = (right[keep].T / values[keep]) @ vectors
    return TorsionalModes(
        model.atom_indices.copy(),
        quartets,
        angles,
        jacobian,
        _rust.project(hessian, jacobian),
        values_out[:count],
        angular,
        basis @ vectors,
        {
            "source_structure_index": model._input_structure_index,
            "coordinate_digest_nm": coordinate_digest(coords),
            "source_n_atoms": len(coords),
            "model": model._model_metadata(),
            "chemical_state_index": state,
            "covalent_bonds_sha256": bond_digest,
            "common_stiffness_scale": not model._method_has_normalized_internal_terms(),
            "metric": "relative nodal masses"
            if mass_metadata
            else "Cartesian Euclidean on modeled atoms",
            **mass_metadata,
            "rank": rank,
            "angle_unit": "radian",
            "solver": "Faer",
        },
        model._credit(
            "torsional_modes", "internal_coordinates", f"molsysmt:{msm.__version__}"
        ),
    )


@signal(tags=["enm", "torsion", "sampling"])
@arg_digest()
def sample_torsional_modes(
    model, torsional_spectrum, mode_amplitudes, *, skip_digestion=False
):
    """Combine signed modal amplitudes in length units and realize finite torsions.

    Supply one column for each returned mode. A row represents one structure.
    The output is superposed on the reference using an unweighted fit on the
    modeled atom axis. For mass-weighted modes the tangent is expressed in
    the same alignment convention before the positional errors are measured.
    """
    if not isinstance(model, AnisotropicNetworkModel) or not isinstance(
        torsional_spectrum, TorsionalModes
    ):
        invalid("torsional_spectrum", "a torsional spectrum and its original ANM")
    modes = torsional_spectrum
    system = model.molecular_system
    reference = puw.get_value(msm.get(system, coordinates=True)[0], to_unit="nm")
    state, bonds, bond_digest = _covalent_state(system)
    if (
        not np.array_equal(model.atom_indices, modes.atom_indices)
        or coordinate_digest(reference) != modes.parameters["coordinate_digest_nm"]
        or state != modes.parameters["chemical_state_index"]
        or bond_digest != modes.parameters["covalent_bonds_sha256"]
    ):
        invalid(
            "torsional_spectrum",
            "the original atom axis, geometry and covalent state of the ANM",
        )
    if not puw.is_quantity(mode_amplitudes) or not puw.are_compatible(
        mode_amplitudes, "nm"
    ):
        invalid("mode_amplitudes", "a quantity of signed amplitudes in length units")
    _dihedral_axis(system, modes.dihedral_quartets, bonds)
    amplitudes = np.atleast_2d(puw.get_value(mode_amplitudes, to_unit="nm"))
    if (
        amplitudes.ndim != 2
        or not len(amplitudes)
        or amplitudes.shape[1] != len(modes.eigenvalues)
        or amplitudes.dtype.kind not in "iuf"
        or not np.isfinite(amplitudes).all()
    ):
        invalid(
            "mode_amplitudes",
            "one finite amplitude per mode for each requested structure",
        )
    increments = amplitudes @ modes.angular_modes_rad_per_nm.T
    if np.any(np.abs(increments) >= np.pi):
        invalid(
            "mode_amplitudes",
            "torsional increments smaller than a half turn on every bond",
        )
    angles = modes.reference_angles_rad + increments
    candidates = _trajectory(
        system, np.broadcast_to(reference, (len(angles), *reference.shape))
    )
    # MolSysMT interprets explicit blocks as a shared pool. Apply each axis
    # with its own covalent block, including when nested rotations overlap.
    for column, quartet in enumerate(modes.dihedral_quartets):
        msm.structure.set_dihedral_angles(
            candidates,
            dihedral_quartets=quartet,
            blocks=[_moving_block(system, quartet, state)],
            angles=puw.quantity(angles[:, column : column + 1], "radian"),
            pbc=False,
            in_place=True,
        )
    msm.structure.least_rmsd_fit(
        candidates,
        selection_fit=model.atom_indices,
        reference_molecular_system=system,
        reference_selection_fit=model.atom_indices,
        in_place=True,
    )
    realized = _angles(candidates, modes.dihedral_quartets)
    if np.max(np.abs((realized - angles + np.pi) % (2 * np.pi) - np.pi)) > 1e-8:
        invalid(
            "dihedral_quartets",
            "torsions whose requested angles are simultaneously realized",
        )
    coordinates = puw.get_value(
        msm.get(candidates, selection=model.atom_indices, coordinates=True),
        to_unit="nm",
    )
    displacement = (coordinates - model._coordinates()).reshape(len(angles), -1)
    tangent = amplitudes @ modes.cartesian_modes.T
    if "relative_nodal_masses" in modes.parameters:
        basis, _, _ = _rigid_basis(model._coordinates(), np.ones(model.n_nodes))
        tangent -= (tangent @ basis) @ basis.T
    normalization = np.sqrt(model.n_nodes)
    return TorsionalSamples(
        candidates,
        model.atom_indices.copy(),
        modes.dihedral_quartets.copy(),
        amplitudes.astype(float, copy=True),
        angles,
        realized,
        np.linalg.norm(displacement, axis=1) / normalization,
        np.linalg.norm(displacement - tangent, axis=1) / normalization,
        {
            **modes.parameters,
            "n_modes": len(modes.eigenvalues),
            "length_unit": "nm",
            "alignment_metric": "Cartesian Euclidean on modeled atoms",
        },
        model._credit(
            "sample_torsional_modes",
            "internal_coordinates",
            f"molsysmt:{msm.__version__}",
        ),
    )


@signal(tags=["enm", "torsion", "sampling"])
@arg_digest()
def sample_torsional_directions(
    model,
    torsional_spectrum,
    modal_coefficients,
    max_torsion_change,
    *,
    skip_digestion=False,
):
    """Realize signed modal directions at the same maximum torsion change.

    Each row of `modal_coefficients` is a nonzero dimensionless direction
    with one column per mode. `max_torsion_change` is a positive angular
    quantity smaller than a half turn, such as `"15 degrees"`. The
    largest absolute torsional increment in each row equals this magnitude.
    All coefficients in a row are scaled by the same positive factor.

    Return a `TorsionalSamples` result with the signed length amplitudes,
    realized angles, reference angles and angular budget. Achieved Cartesian
    displacements can differ between directions within the same budget.
    """
    if not isinstance(torsional_spectrum, TorsionalModes):
        invalid("torsional_spectrum", "a torsional spectrum and its original ANM")
    try:
        angle = (
            puw.quantity(max_torsion_change)
            if isinstance(max_torsion_change, str)
            else max_torsion_change
        )
        if not puw.is_quantity(angle) or not puw.are_compatible(angle, "radian"):
            invalid("max_torsion_change", "an explicit scalar angle")
        limit = puw.get_value(angle, to_unit="radian")
    except (QuantityArgumentError, TypeError, ValueError):
        invalid("max_torsion_change", "an explicit scalar angle")
    if (
        isinstance(limit, (bool, np.bool_))
        or np.ndim(limit)
        or not np.isfinite(limit)
        or not 0 < limit < np.pi
    ):
        invalid("max_torsion_change", "a positive angle smaller than a half turn")
    if modal_coefficients is None:
        invalid("modal_coefficients", "nonzero modal directions")
    directions = np.atleast_2d(modal_coefficients)
    modes = torsional_spectrum
    if directions.ndim != 2 or directions.shape[1] != len(modes.eigenvalues):
        invalid("modal_coefficients", "one signed coefficient per mode for every draw")
    scale = np.max(np.abs(directions), axis=1)
    if np.any(scale == 0):
        invalid("modal_coefficients", "nonzero modal directions")
    directions = directions / scale[:, None]
    peak = np.max(np.abs(directions @ modes.angular_modes_rad_per_nm.T), axis=1)
    if not np.isfinite(peak).all() or np.any(peak <= 0):
        invalid("modal_coefficients", "directions that realize a finite angular change")
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        amplitudes = (directions / peak[:, None]) * limit
    samples = sample_torsional_modes(
        model, modes, puw.quantity(amplitudes, "nm"), skip_digestion=True
    )
    return replace(
        samples,
        parameters={
            **samples.parameters,
            "max_torsion_change_rad": float(limit),
            "reference_angles_rad": modes.reference_angles_rad.tolist(),
        },
    )
