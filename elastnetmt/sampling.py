"""Prescribed and seeded sampling of selected elastic-network modes."""

import hashlib
import json
from dataclasses import dataclass
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking
from ._private.archive import (
    _chemical_states,
    _coordinates_nm,
    atom_axis,
    check_crystal_mapping,
    check_rigid_block_axes,
    checked_payload,
    read_molecular_payload,
    read_snapshot_archive,
    write_snapshot_archive,
)
from ._private.arguments import invalid
from ._private.interpolation import (
    check_interpolation_engine,
    interpolation_references,
    prepare_projection,
    radial_interpolation_settings,
)
from ._private.low_modes import LowModeSpectrum
from ._private.network_analysis import ReducedNetwork
from ._private.rigid_sampling import output_blocks, rigid_coordinates
from ._pyunitwizard import puw
from .dynamics import (
    ConformationalPath,
    _check_path_archive,
    _conformer_target,
    _trajectory,
)
from .encom import PreparedENCoM
from .model import AnisotropicNetworkModel
from .variants import (
    BlockNetwork,
    GeneralizedAnisotropicNetworkModel,
    ImplicitMembraneANM,
    TensorialNetworkModel,
)

_SCHEMA = "elastnetmt.mode_samples@1"
_FIT_SCHEMA = "elastnetmt.fitted_mode_samples@1"
_PROPOSAL_DESIGNS = ("explicit", "uniform", "gaussian", "grid", "fit")
_ARRAYS = (
    "atom_indices",
    "node_indices_on_output",
    "mode_indices",
    "mode_directions",
    "reference_coordinates_nm",
    "coefficients_nm",
    "realized_coefficients_nm",
    "nodal_rms_nm",
    "off_subspace_rms_nm",
)
_SCHEMA_ARRAYS = {
    _SCHEMA: _ARRAYS,
    _FIT_SCHEMA: (*_ARRAYS, "fit_target_displacements_nm"),
}


@dataclass(frozen=True)
class ModeSamples:
    """Mapped MolSysMT structures and their signed mode coefficients.

    ``atom_indices`` maps the output to the reference system.
    ``node_indices_on_output`` locates the sampled nodes in that output, in
    model order. ``mode_directions`` is the signed, dimensionless basis with
    shape ``(n_modes, n_nodes, 3)`` and unit nodal RMS per direction. Coefficient
    rows and displacement diagnostics follow the output structure order.

    The reference coordinates and generated structures share a Cartesian
    coordinate system. The samples are geometric proposals. The result
    contains the chemical state of the reference structure and method
    attribution from the calculation that produced it.
    """

    molecular_system: object
    atom_indices: np.ndarray
    node_indices_on_output: np.ndarray
    mode_indices: np.ndarray
    mode_directions: np.ndarray
    reference_coordinates_nm: np.ndarray
    coefficients_nm: np.ndarray
    realized_coefficients_nm: np.ndarray
    nodal_rms_nm: np.ndarray
    off_subspace_rms_nm: np.ndarray
    parameters: dict
    attribution: dict
    fit_target_displacements_nm: np.ndarray | None = None

    def __post_init__(self):
        fields = (
            _ARRAYS
            if self.fit_target_displacements_nm is None
            else _SCHEMA_ARRAYS[_FIT_SCHEMA]
        )
        for name in fields:
            value = np.array(getattr(self, name), copy=True)
            value.flags.writeable = False
            object.__setattr__(self, name, value)

    @property
    def structure_indices(self):
        """Zero-based indices of the sampled structures in the returned system."""
        return np.arange(len(self.coefficients_nm))

    @property
    def node_atom_indices(self):
        """Modeled atom indices on the original reference system."""
        return self.atom_indices[self.node_indices_on_output]

    @property
    def coefficients(self):
        """Requested signed coefficients as a length quantity."""
        return puw.quantity(self.coefficients_nm, "nm")

    @property
    def realized_coefficients(self):
        """Coefficients fitted to the sampled node coordinates."""
        return puw.quantity(self.realized_coefficients_nm, "nm")

    @property
    def nodal_rms(self):
        """Realized nodal RMS displacement for each structure."""
        return puw.quantity(self.nodal_rms_nm, "nm")

    @property
    def off_subspace_rms(self):
        """Nodal RMS displacement outside the selected signed basis."""
        return puw.quantity(self.off_subspace_rms_nm, "nm")

    @property
    def fit_atom_indices(self):
        """Original atom indices in the observed displacement order for a fit."""
        if self.fit_target_displacements_nm is None:
            return None
        return self.node_atom_indices[self.parameters["fit"]["node_indices"]]

    @property
    def fit_target_displacements(self):
        """Observed displacements as a length quantity on the fit atom axis."""
        if self.fit_target_displacements_nm is None:
            return None
        return puw.quantity(self.fit_target_displacements_nm, "nm")

    @property
    def fit_rms_error(self):
        """RMS residual of the linear fit on the observed nodes."""
        if self.fit_target_displacements_nm is None:
            return None
        local = _fit_basis(self.mode_directions, self.parameters["fit"]["node_indices"])
        error = _fit_rms_error(
            local, self.coefficients_nm, self.fit_target_displacements_nm
        )
        return puw.quantity(error, "nm")

    def save(self, path):
        """Write a new NPZ archive containing an H5MSM 1.0 molecular snapshot."""
        _check_archive_contents(self)
        schema = _SCHEMA if self.fit_target_displacements_nm is None else _FIT_SCHEMA
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": schema,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _SCHEMA_ARRAYS[schema]},
        )

    @classmethod
    def load(cls, path):
        """Reopen the original structures, numerical arrays and attribution."""
        molecular_system, arrays, data = read_snapshot_archive(path, _SCHEMA_ARRAYS)
        result = cls(
            molecular_system,
            parameters=data["parameters"],
            attribution=data["attribution"],
            **arrays,
        )
        _check_archive_contents(result)
        return result


def _write_mapped_path(path, result, schema, units, arrays):
    with TemporaryDirectory() as directory:
        target_path = Path(directory) / "targets.npz"
        result.targets.save(target_path)
        targets = np.frombuffer(target_path.read_bytes(), dtype=np.uint8)
    write_snapshot_archive(
        path,
        result.molecular_system,
        {
            "schema": schema,
            "parameters": result.parameters,
            "attribution": result.attribution,
            "units": units,
            "targets_sha256": hashlib.sha256(targets).hexdigest(),
        },
        targets=targets,
        **arrays,
    )


def _read_mapped_path(path, axes, schemas):
    with np.load(path, allow_pickle=False) as archive:
        if "metadata" not in archive.files:
            invalid("path", "metadata for a mapped path archive")
        metadata_array = archive["metadata"]
        if metadata_array.ndim != 0 or metadata_array.dtype.kind != "U":
            invalid("path", "JSON metadata for a mapped path archive")
        try:
            metadata = json.loads(metadata_array.item())
        except json.JSONDecodeError:
            invalid("path", "JSON metadata for a mapped path archive")
        schema = metadata.get("schema") if isinstance(metadata, dict) else None
        if not isinstance(schema, str) or schema not in schemas:
            invalid("path", "a supported mapped path archive schema")
        units, target_type = schemas[schema]
        if (
            set(archive.files) != {"metadata", "targets", "h5msm", *axes, *units}
            or metadata.get("units") != units
            or not all(
                isinstance(metadata.get(key), dict)
                for key in ("parameters", "attribution")
            )
        ):
            invalid("path", f"metadata and recorded units for {schema}")
        raw = checked_payload(
            archive["targets"], metadata.get("targets_sha256"), target_type.__name__
        )
        snapshot = archive["h5msm"]
        arrays = {name: archive[name] for name in (*axes, *units)}
    with TemporaryDirectory() as directory:
        target_path = Path(directory) / "targets.npz"
        target_path.write_bytes(raw)
        targets = target_type.load(target_path)
    system = read_molecular_payload(snapshot, metadata.get("h5msm_sha256"))
    return system, targets, arrays, metadata


def _target_atom_axes(targets):
    from .torsion import TorsionalSamples

    if isinstance(targets, ConformationalPath):
        return targets.source_atoms, np.arange(len(targets.source_atoms))
    if isinstance(targets, TorsionalSamples):
        return np.arange(
            msm.get(targets.molecular_system, n_atoms=True)
        ), targets.atom_indices
    return targets.atom_indices, targets.node_indices_on_output


def _source_atom_indices(molecular_system, targets, atom_map):
    indices = np.full(msm.get(molecular_system, n_atoms=True), -1, dtype=int)
    mapped = atom_map >= 0
    atoms, _ = _target_atom_axes(targets)
    indices[atom_map[mapped]] = atoms[mapped]
    return indices


def _check_archive_contents(result):
    """Verify the sampled axes and chemical-state mapping before IO."""
    for axis in (
        result.atom_indices,
        result.node_indices_on_output,
        result.mode_indices,
    ):
        if (
            axis.ndim != 1
            or axis.dtype.kind not in "iu"
            or not axis.size
            or np.any(axis < 0)
            or np.unique(axis).size != axis.size
        ):
            invalid("path", "distinct nonnegative atom, node and mode axes")
    n_atoms = len(result.atom_indices)
    n_nodes = len(result.node_indices_on_output)
    n_modes = len(result.mode_indices)
    source_count = result.parameters.get("source_atom_count")
    if (
        type(source_count) is not int
        or np.any(result.atom_indices >= source_count)
        or np.any(result.node_indices_on_output >= n_atoms)
        or not 1 <= n_modes <= 3
        or result.coefficients_nm.ndim != 2
        or not len(result.coefficients_nm)
    ):
        invalid("path", "consistent source, node and mode indices")
    model = result.parameters.get("model")
    if isinstance(model, dict):
        check_crystal_mapping(model, result.atom_indices[result.node_indices_on_output])
    if result.parameters.get("reconstruction") == "rigid_blocks":
        blocks = model.get("rigid_blocks") if isinstance(model, dict) else None
        output = result.parameters.get("rigid_block_indices_on_output")
        check_rigid_block_axes(blocks, output, result.node_indices_on_output, n_atoms)
    n_structures = len(result.coefficients_nm)
    for array, shape in (
        (result.mode_directions, (n_modes, n_nodes, 3)),
        (result.reference_coordinates_nm, (n_atoms, 3)),
        (result.coefficients_nm, (n_structures, n_modes)),
        (result.realized_coefficients_nm, (n_structures, n_modes)),
        (result.nodal_rms_nm, (n_structures,)),
        (result.off_subspace_rms_nm, (n_structures,)),
    ):
        if (
            array.shape != shape
            or array.dtype.kind not in "iuf"
            or not np.isfinite(array).all()
        ):
            invalid("path", "finite arrays on the recorded sampling axes")
    coordinates = _coordinates_nm(result.molecular_system)
    if (
        coordinates.shape != (n_structures, n_atoms, 3)
        or not np.isfinite(coordinates).all()
    ):
        invalid("path", "molecular structures on the saved atom axis")
    if (
        _chemical_states(result.molecular_system, n_structures)
        != [result.parameters.get("source_chemical_state_index")] * n_structures
    ):
        invalid("path", "the recorded chemical state for every sampled structure")
    if "coverage" in result.parameters or "proposal_counts" in result.parameters:
        if result.parameters.get("coverage") != "geometric" or result.parameters.get(
            "proposal_counts"
        ) != {"proposed": n_structures, "accepted": n_structures, "rejected": 0}:
            invalid("path", "geometric proposal counts consistent with the structures")
    _check_fit_archive(result, n_nodes, n_modes, n_structures)


def _check_fit_archive(result, n_nodes, n_modes, n_structures):
    observed = result.fit_target_displacements_nm
    if result.parameters.get("design") != "fit":
        if observed is not None:
            invalid("path", "the fit design for archived target displacements")
        return
    fit = result.parameters.get("fit")
    if not isinstance(fit, dict) or fit.get("length_unit") != "nm":
        invalid("path", "mode fit settings with target displacements in nanometers")
    nodes = atom_axis(fit.get("node_indices"), n_nodes)
    rank = fit.get("rank")
    tolerance = fit.get("relative_rank_tolerance")
    try:
        singular = np.asarray(fit.get("singular_values"))
    except (TypeError, ValueError):
        invalid("path", "singular values on the recorded fit mode axis")
    if (
        observed is None
        or observed.shape != (n_structures, len(nodes), 3)
        or observed.dtype.kind not in "iuf"
        or not np.isfinite(observed).all()
        or type(rank) is not int
        or not 0 <= rank <= n_modes
        or type(tolerance) not in (int, float)
        or not 0 < tolerance < 1
        or singular.shape != (n_modes,)
        or singular.dtype.kind not in "iuf"
        or not np.isfinite(singular).all()
        or np.any(singular < 0)
    ):
        invalid("path", "finite target displacements and diagnostics on the fit axes")
    local = _fit_basis(result.mode_directions, nodes)
    residual = _fit_rms_error(local, result.coefficients_nm, observed)
    if not np.isfinite(residual).all():
        invalid("path", "finite RMS residuals on the fit nodes")


def _check_sampling_model(model):
    if (
        type(model)
        not in (
            AnisotropicNetworkModel,
            GeneralizedAnisotropicNetworkModel,
            TensorialNetworkModel,
            ImplicitMembraneANM,
            PreparedENCoM,
            BlockNetwork,
            ReducedNetwork,
        )
        or model._components != 3
        or model._network.periodic
    ):
        invalid("model", "an isolated Cartesian ANM, RTB or reduced ANM")
    if type(model) is BlockNetwork and not model._block_axes:
        invalid("model", "an RTB model with the partition from rigid_blocks")


def _sampling_spectrum(model, spectrum, sparse):
    if spectrum is None:
        return model
    if sparse:
        invalid("spectrum", "either a solved spectrum or an explicit sparse solve")
    if spectrum is model:
        return model
    if not (
        isinstance(spectrum, LowModeSpectrum)
        and spectrum._source_model() is model
        and spectrum._source_network is model._network
        and spectrum._full_node_axis
    ):
        invalid(
            "spectrum",
            "a current low-mode spectrum of this model on its full node axis",
        )
    return spectrum


def _basis(model, modes, sparse, eigen_tolerance, max_iterations, spectrum=None):
    ceiling = max(modes)
    if ceiling >= 3 * model.n_nodes:
        invalid("modes", "indices within the positive ANM spectrum")
    spectrum = _sampling_spectrum(model, spectrum, sparse)
    if sparse:
        if type(model) is not AnisotropicNetworkModel:
            invalid("sparse", "an ordinary isolated ANM for sparse mode sampling")
        with _without_tracking():
            spectrum = model.get_low_modes(
                ceiling + 1,
                eigen_tolerance=eigen_tolerance,
                max_iterations=max_iterations,
            )
    vectors = spectrum.get_modes()
    if ceiling >= len(vectors):
        invalid("modes", f"indices smaller than {len(vectors)}")
    indices = np.asarray(modes, dtype=int)
    selected = vectors[indices]
    norms = np.linalg.norm(selected.reshape(len(modes), -1), axis=1)
    mode_rms = norms / np.sqrt(model.n_nodes)
    return spectrum, selected / mode_rms[:, None, None], mode_rms


def _fit_basis(directions, nodes):
    return directions[:, nodes].reshape(len(directions), -1).T


def _fit_rms_error(basis, coefficients, target):
    with np.errstate(over="ignore", invalid="ignore"):
        residual = coefficients @ basis.T - target.reshape(len(target), -1)
        return np.linalg.norm(residual, axis=1) / np.sqrt(target.shape[1])


def _target_coordinates(targets, coefficients):
    """Evaluate the recorded model's proposal map on the retained nodes."""
    anchors = targets.reference_coordinates_nm[targets.node_indices_on_output]
    directions = targets.mode_directions
    if targets.parameters.get("reconstruction") == "rigid_blocks":
        blocks = [
            np.asarray(axis) for axis in targets.parameters["model"]["rigid_blocks"]
        ]
        return rigid_coordinates(
            anchors, anchors, directions, coefficients, blocks, blocks
        )
    displacement = coefficients @ directions.reshape(len(directions), -1)
    return anchors + displacement.reshape(len(coefficients), len(anchors), 3)


def _path_target_coordinates(targets):
    """Return the path's restraint knots in nanometers and modeled node order."""
    if isinstance(targets, ConformationalPath):
        return _check_path_archive(targets)
    return _target_coordinates(targets, targets.coefficients_nm)


def _sampling_reference(model, output_selection):
    if isinstance(output_selection, str) and output_selection == "auto":
        output_selection = (
            None
            if type(model) is ReducedNetwork and model._environment_transform is None
            else "all"
        )
    template, atoms, node_positions = _conformer_target(model, None, output_selection)
    reference = _coordinates_nm(template)[0]
    if not np.isfinite(reference).all():
        invalid("output_selection", "finite target coordinates")
    if not np.allclose(
        reference[node_positions], model._coordinates(), rtol=1e-12, atol=1e-12
    ):
        invalid("model", "coordinates consistent with the solved network")
    return template, atoms, node_positions, reference


def _sampling_environment(model, atoms, anchors, fields):
    """Add harmonic environment anchors when selected for output."""
    if type(model) is not ReducedNetwork:
        return model.atom_indices, anchors, fields, None
    environment = model.environment_atom_indices
    recovered = environment[np.isin(environment, atoms)]
    if not len(recovered):
        return model.atom_indices, anchors, fields, recovered
    if model._environment_transform is None:
        invalid(
            "output_selection",
            "a reduction with retain_environment=True to include environment nodes",
        )
    coordinates = _coordinates_nm(model.molecular_system)[0, environment]
    if not np.allclose(
        coordinates, model._environment_coordinates, rtol=1e-12, atol=1e-12
    ):
        invalid("model", "environment coordinates consistent with the reduced network")
    return (
        np.concatenate((model.atom_indices, environment)),
        np.concatenate((anchors, coordinates)),
        np.concatenate((fields, model._lift_environment(fields)), axis=1),
        recovered,
    )


def _geometric_samples(
    model,
    spectrum,
    modes,
    directions,
    coefficients,
    *,
    output_selection,
    reconstruction,
    interpolation_scope,
    interpolation_engine,
    operation,
    design,
    interpolation_cache=None,
    fit_target_displacements_nm=None,
):
    rigid = type(model) is BlockNetwork
    reduced = type(model) is ReducedNetwork
    if reconstruction is None:
        reconstruction = "rigid_blocks" if rigid else "lindelint"
    if (reconstruction == "rigid_blocks") != rigid:
        invalid(
            "reconstruction",
            "rigid_blocks for RTB, or lindelint, radial or residue for Cartesian ANM",
        )
    check_interpolation_engine(reconstruction, interpolation_engine)
    if interpolation_cache is not None and (
        reconstruction != "lindelint" or interpolation_engine != "vectorized"
    ):
        invalid(
            "interpolation_cache",
            "LinDelInt reconstruction with interpolation_engine='vectorized'",
        )
    template, atoms, node_positions, reference = _sampling_reference(
        model, output_selection
    )
    anchors = reference[node_positions]

    n_modes, n_nodes, _ = directions.shape
    scope = (
        None
        if rigid
        else "residue"
        if reconstruction == "residue"
        else interpolation_scope
    )
    source_state = _chemical_states(template, 1)[0]
    group_state = (
        source_state
        if scope == "component" and source_state is not None
        else "reference"
    )
    executed_engine = None
    methods = ["gaussian_mode_sampling"] if design["design"] == "gaussian" else []
    if fit_target_displacements_nm is not None:
        methods.append(f"molsysmt:{msm.__version__}")
    anchor_atoms, projection_coordinates, projection_directions, recovered = (
        _sampling_environment(model, atoms, anchors, directions)
    )
    target_blocks = (
        output_blocks(
            model.molecular_system, model.atom_indices, atoms, model._block_axes
        )
        if rigid
        else ()
    )
    if rigid and np.any(coefficients):
        coordinates = rigid_coordinates(
            reference,
            anchors,
            directions,
            coefficients,
            model._block_axes,
            target_blocks,
        )
    elif np.any(coefficients):
        projection = prepare_projection(
            model.molecular_system,
            anchor_atoms,
            atoms,
            scope,
            chemical_state=group_state,
        )
        if reconstruction == "residue" and len(
            projection.anchor_targets
        ) > np.count_nonzero(np.isin(atoms, anchor_atoms)):
            methods.append("residue_extension")
        basis, executed_engine = projection.apply_cartesian(
            projection_coordinates,
            projection_directions,
            reference,
            interpolation_engine,
            reconstruction=reconstruction,
            interpolation_cache=interpolation_cache,
        )
        with np.errstate(over="ignore", invalid="ignore"):
            coordinates = coefficients @ basis.reshape(n_modes, -1)
            coordinates = coordinates.reshape(len(coefficients), len(atoms), 3)
            coordinates += reference
    else:
        coordinates = np.broadcast_to(
            reference, (len(coefficients), *reference.shape)
        ).copy()
    if not np.isfinite(coordinates).all():
        invalid("coefficients", "displacements and coordinates within numerical range")

    molecular_system = _trajectory(template, coordinates)
    expected_states = [source_state] * len(coefficients)
    if _chemical_states(molecular_system, len(coefficients)) != expected_states:
        msm.set(molecular_system, structure_chemical_state_index=expected_states)

    moved = _coordinates_nm(molecular_system)[:, node_positions] - anchors
    nodal_basis = directions.reshape(n_modes, -1)
    observed = moved.reshape(len(coefficients), -1)
    fitted, _, rank, _ = np.linalg.lstsq(nodal_basis.T, observed.T, rcond=None)
    if rank != n_modes:
        invalid("modes", "independent directions on the modeled nodes")
    residual = observed - fitted.T @ nodal_basis
    nodal_rms = np.linalg.norm(observed, axis=1) / np.sqrt(n_nodes)
    off_subspace_rms = np.linalg.norm(residual, axis=1) / np.sqrt(n_nodes)
    if not all(
        np.isfinite(array).all() for array in (fitted, nodal_rms, off_subspace_rms)
    ):
        invalid("coefficients", "finite realized displacements and diagnostics")

    model_metadata = spectrum._model_metadata()
    model_metadata.pop("source_frame", None)
    model_metadata["type"] = type(model).__name__
    if reduced and model.mass_matrix is not None:
        source_mass = model_metadata["relaxation"]["source_masses"]
        model_metadata["relaxation"]["selected_mode_mass_metric"] = {
            "value": (nodal_basis @ model.mass_matrix @ nodal_basis.T).tolist(),
            "unit": "dimensionless" if source_mass is None else source_mass["unit"],
        }
    return ModeSamples(
        molecular_system,
        atoms,
        node_positions,
        modes,
        directions,
        reference,
        coefficients,
        fitted.T,
        nodal_rms,
        off_subspace_rms,
        {
            "model": model_metadata,
            "source_structure_index": model._input_structure_index,
            "source_chemical_state_index": source_state,
            "source_atom_count": int(msm.get(model.molecular_system, n_atoms=True)),
            "alignment": "reference_cartesian",
            "coverage": "geometric",
            "proposal_counts": {
                "proposed": len(coefficients),
                "accepted": len(coefficients),
                "rejected": 0,
            },
            "reconstruction": reconstruction,
            "interpolation_scope": scope,
            "interpolation_engine": executed_engine,
            **radial_interpolation_settings(executed_engine),
            "component_chemical_state": group_state if scope == "component" else None,
            **(
                {
                    "rigid_block_indices_on_output": [
                        axis.tolist() for axis in target_blocks
                    ],
                    "amplitude_metric": "tangent_cartesian_nodal_rms",
                }
                if rigid
                else {}
            ),
            **(
                {"recovered_environment_atom_indices": recovered.tolist()}
                if reduced
                else {}
            ),
            **design,
        },
        spectrum._credit(
            operation, *methods, *interpolation_references(executed_engine)
        ),
        fit_target_displacements_nm=fit_target_displacements_nm,
    )


def _check_budget(count, max_structures):
    if count > max_structures:
        invalid("max_structures", f"at least {count} for the requested sampling design")


def _check_bounds(bounds, n_modes):
    if bounds is None:
        invalid("bounds", "a lower and upper length for each mode")
    if n_modes == 1 and bounds.ndim == 1:
        bounds = bounds[None, :]
    if bounds.shape != (n_modes, 2) or np.any(bounds[:, 0] > bounds[:, 1]):
        invalid("bounds", "ordered lower and upper lengths for each mode")
    return bounds


def _grid_coefficients(bounds, shape, max_structures):
    count = prod(shape)
    _check_budget(count, max_structures)
    axes = []
    for (lower, upper), size in zip(bounds, shape, strict=True):
        if size == 1:
            axes.append(np.array([0.5 * lower + 0.5 * upper]))
            continue
        with np.errstate(over="ignore", invalid="ignore"):
            axis = np.linspace(lower, upper, size)
        if not np.isfinite(axis).all() or np.any(axis[1:] <= axis[:-1]):
            invalid("bounds", "finite distinct values along each grid axis")
        axes.append(axis)
    grid = np.meshgrid(*axes, indexing="ij", copy=False)
    return np.stack(grid, axis=-1).reshape(count, len(shape))


def _gaussian_coefficients(
    spectrum, modes, directions, mode_rms, n_samples, seed, mean_rms
):
    values = spectrum.get_eigenvalues()[list(modes)]
    if not np.isfinite(values).all() or np.any(values <= 0):
        invalid("modes", "finite positive eigenvalues for the selected Gaussian modes")
    # Use relative scales so uniform stiffness changes leave the design unchanged.
    relative_std = np.sqrt(values.min()) / np.sqrt(values)
    relative_std *= mode_rms / mode_rms.max()
    relative_std /= relative_std.max()
    generator = np.random.Generator(np.random.PCG64(seed))
    draws = generator.standard_normal((n_samples, len(modes)))
    draws *= relative_std
    flat = directions.reshape(len(modes), -1)
    metric = (flat @ flat.T) / directions.shape[1]
    rms = np.sqrt(np.einsum("si,ij,sj->s", draws, metric, draws))
    # The requested target is the mean of the per-structure RMS values.
    mean = rms.mean()
    if mean <= 0 or not np.isfinite(mean):
        invalid("mean_rms", "a Gaussian design with nonzero finite nodal displacements")
    with np.errstate(over="ignore", invalid="ignore"):
        coefficients = (draws / mean) * mean_rms
    if not np.isfinite(coefficients).all():
        invalid("mean_rms", "coefficients within numerical range")
    return coefficients, {
        "design": "gaussian",
        "seed": seed,
        "random_bit_generator": "PCG64",
        "mean_rms": {"value": mean_rms, "unit": "nm"},
        "selected_eigenvalues": {"value": values.tolist(), "unit": "dimensionless"},
        "relative_standard_deviations": {
            "value": relative_std.tolist(),
            "unit": "dimensionless",
        },
    }


@signal(tags=["enm", "sampling"])
@arg_digest()
def sample_modes(
    model,
    modes,
    coefficients=None,
    *,
    bounds=None,
    grid_shape=None,
    distribution=None,
    mean_rms=None,
    n_samples=None,
    seed=0,
    max_structures=256,
    output_selection="auto",
    reconstruction=None,
    interpolation_scope="global",
    interpolation_engine="vectorized",
    interpolation_cache=None,
    sparse=False,
    spectrum=None,
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Generate structures from explicit, gridded or seeded mode coefficients.

    Select one to three distinct zero-based positive modes of an isolated
    ordinary, generalized, tensorial or implicit-membrane ANM, an RTB model
    or a Cartesian VSA reduction, including an explicit environment.
    Give ``coefficients`` as a length quantity with one column per mode, for
    example ``'[[-0.2, 0.1], [0, 0]] nm'``. A vector represents one proposal
    for several modes, or several proposals for a single mode. Alternatively
    give ``bounds`` with one lower and upper length per mode and ``n_samples``
    for seeded uniform draws within those bounds. Each row yields one structure.

    Pair ``bounds`` with ``grid_shape`` for a regular grid. Give the number of
    points per mode, or an integer for a single mode. Each axis includes its
    bounds when it has at least two points. A singleton axis uses the interval
    midpoint. The final selected mode varies fastest. The product of the axis
    sizes must fit within ``max_structures``.

    Set ``distribution="gaussian"`` and ``n_samples`` for Gaussian draws with
    relative standard deviations proportional to the inverse square roots of
    the selected eigenvalues in the original eigenvector normalization. A
    common factor sets the mean nodal RMS in the linear mode subspace to
    ``mean_rms``, which defaults to 1 Å. Each structure retains its own
    sampled amplitude.

    Each coefficient multiplies a direction with unit nodal RMS. Set
    ``output_selection=None`` for modeled atoms only. By default VSA returns
    the retained nodes, or the full structure with harmonic recovery when the
    reduction was created with ``retain_environment=True``. Other models
    default to the full structure. Other selections must include all model
    nodes. For Cartesian models, ``reconstruction='residue'`` translates
    unmodeled atoms with the sole modeled atom in their residue.
    ``reconstruction='radial'`` uses SciPy's linear radial basis with an
    affine tail and zero smoothing. It requires distinct, well-conditioned
    3D anchors in each interpolated group. Both radial and LinDelInt use
    the global, chain or component ``interpolation_scope``. RTB uses
    finite rigid motions, with amplitudes defined in the tangent subspace.
    Pass a shared :class:`~elastnetmt.ModeInterpolationCache` as
    ``interpolation_cache`` to reuse LinDelInt maps between calls with the
    default interpolation engine. The maps rebuild when the ordered geometry
    changes. Use ``ModeInterpolationCache(fallback=True)`` to allow vectorized
    interpolation on LinDelInt installations without PreparedMap.
    Set ``sparse=True`` to use the certified low-mode window through the
    largest selected index for an ordinary ANM.
    Pass ``spectrum=model.get_low_modes(k)`` to reuse that window's exact
    signed basis on the original model. Leave ``sparse=False`` in this case.
    """
    n_modes = len(modes)
    if mean_rms is not None and distribution != "gaussian":
        invalid("mean_rms", "the gaussian distribution")
    if grid_shape is not None:
        if (
            coefficients is not None
            or n_samples is not None
            or distribution is not None
        ):
            invalid("grid_shape", "a grid specified only by axis sizes and bounds")
        if len(grid_shape) != n_modes:
            invalid("grid_shape", "one axis size per selected mode")
        bounds = _check_bounds(bounds, n_modes)
        coefficients = _grid_coefficients(bounds, grid_shape, max_structures)
        design = {
            "design": "grid",
            "grid_shape": list(grid_shape),
            "bounds_nm": bounds.tolist(),
        }
    elif distribution == "gaussian":
        if coefficients is not None or bounds is not None or n_samples is None:
            invalid(
                "distribution",
                "a Gaussian design with n_samples and neither bounds nor explicit coefficients",
            )
        _check_budget(n_samples, max_structures)
    elif coefficients is None:
        if bounds is None or n_samples is None:
            invalid("coefficients", "a coefficient table or bounds with n_samples")
        bounds = _check_bounds(bounds, n_modes)
        _check_budget(n_samples, max_structures)
        try:
            coefficients = np.random.default_rng(seed).uniform(
                bounds[:, 0], bounds[:, 1], size=(n_samples, n_modes)
            )
        except (OverflowError, ValueError):
            invalid("bounds", "a finite representable interval for each mode")
        design = {"design": "uniform", "seed": seed, "bounds_nm": bounds.tolist()}
    else:
        if bounds is not None or n_samples is not None or distribution is not None:
            invalid("coefficients", "a table supplied without bounds or n_samples")
        if coefficients.ndim <= 1:
            if n_modes == 1:
                coefficients = coefficients.reshape(-1, 1)
            else:
                coefficients = np.atleast_2d(coefficients)
        if (
            coefficients.ndim != 2
            or coefficients.shape[1] != n_modes
            or not len(coefficients)
        ):
            invalid("coefficients", "a nonempty length table with one column per mode")
        _check_budget(len(coefficients), max_structures)
        design = {"design": "explicit"}
    _check_sampling_model(model)
    spectrum, directions, mode_rms = _basis(
        model, modes, sparse, eigen_tolerance, max_iterations, spectrum
    )
    if distribution == "gaussian":
        magnitude = (
            0.1 if mean_rms is None else float(puw.get_value(mean_rms, to_unit="nm"))
        )
        coefficients, design = _gaussian_coefficients(
            spectrum, modes, directions, mode_rms, n_samples, seed, magnitude
        )
    return _geometric_samples(
        model,
        spectrum,
        modes,
        directions,
        coefficients,
        output_selection=output_selection,
        reconstruction=reconstruction,
        interpolation_scope=interpolation_scope,
        interpolation_engine=interpolation_engine,
        interpolation_cache=interpolation_cache,
        operation="sample_modes",
        design=design,
    )


@signal(tags=["enm", "sampling", "projection"])
@arg_digest()
def fit_mode_samples(
    model,
    modes,
    target_displacement,
    *,
    nodes=None,
    max_structures=256,
    output_selection="auto",
    reconstruction=None,
    interpolation_scope="global",
    interpolation_engine="vectorized",
    sparse=False,
    spectrum=None,
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Fit signed mode mixtures to a displacement and generate mapped structures.

    Select one to three positive mode indices. Supply a length quantity with
    shape ``(n_fit_nodes, 3)`` or a batch with a leading structure axis. The
    observed displacements must be aligned to the model's reference Cartesian
    axes. ``nodes`` gives ordered model-node positions or a MolSysMT selection
    in model order. The default fits all nodes.

    Joint Cartesian least squares gives length coefficients on unit nodal RMS
    directions. A rank-deficient selection uses the minimum coefficient-norm
    solution and reports its rank and singular values. The result keeps the
    observed displacements, their atom map and the linear fit's RMS residual
    on the fit nodes. Each target gives one structure on the full model basis.
    For RTB, the fit uses tangent directions and reconstruction applies finite
    rotations. Other reconstruction options follow :func:`sample_modes`.
    """
    _check_sampling_model(model)
    axis = model._axis(nodes)
    target = target_displacement
    shape = (len(axis), 3)
    if target is not None and target.shape == shape:
        target = target[None]
    if (
        target is None
        or target.ndim != 3
        or target.shape[1:] != shape
        or len(target) == 0
    ):
        invalid(
            "target_displacement", f"shape {shape} or a nonempty batch of that shape"
        )
    _check_budget(len(target), max_structures)
    spectrum, directions, _ = _basis(
        model, modes, sparse, eigen_tolerance, max_iterations, spectrum
    )
    local = _fit_basis(directions, axis)
    observations = target.reshape(len(target), -1)
    tolerance = float(np.finfo(local.dtype).eps * max(local.shape))
    try:
        fitted, _, rank, singular = np.linalg.lstsq(
            local, observations.T, rcond=tolerance
        )
    except np.linalg.LinAlgError:
        invalid("target_displacement", "a numerically resolvable linear fit")
    coefficients = fitted.T
    if (
        not np.isfinite(coefficients).all()
        or not np.isfinite(_fit_rms_error(local, coefficients, target)).all()
    ):
        invalid("target_displacement", "finite fitted coefficients and residuals")
    return _geometric_samples(
        model,
        spectrum,
        modes,
        directions,
        coefficients,
        output_selection=output_selection,
        reconstruction=reconstruction,
        interpolation_scope=interpolation_scope,
        interpolation_engine=interpolation_engine,
        operation="fit_mode_samples",
        design={
            "design": "fit",
            "fit": {
                "node_indices": axis.tolist(),
                "rank": int(rank),
                "singular_values": singular.tolist(),
                "relative_rank_tolerance": tolerance,
                "length_unit": "nm",
            },
        },
        fit_target_displacements_nm=target,
    )


@signal(tags=["enm", "sampling"])
@arg_digest()
def traverse_modes(
    model,
    modes,
    *,
    weights=None,
    amplitude="1 angstrom",
    steps_per_direction=8,
    direction="both",
    max_structures=256,
    output_selection="auto",
    reconstruction=None,
    interpolation_scope="global",
    interpolation_engine="vectorized",
    interpolation_cache=None,
    sparse=False,
    spectrum=None,
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Follow a signed line along one mode or a fixed mixture of two or three.

    ``weights`` are signed relative coefficients, with equal weights by
    default. ``amplitude`` is the terminal nodal RMS of the combined linear
    direction. For RTB the realized RMS is measured after applying the finite
    rotations. Include the reference once and take the requested number of
    steps on each side selected by ``direction``. The reconstruction and
    selection options have the same meanings as in :func:`sample_modes`.
    """
    weights = np.ones(len(modes)) if weights is None else weights
    if weights.shape != (len(modes),):
        invalid("weights", "one relative weight per selected mode")
    magnitude = float(puw.get_value(amplitude, to_unit="nm"))
    scale = np.max(np.abs(weights))
    if magnitude > 0 and scale == 0:
        invalid("weights", "a nonzero direction for a nonzero amplitude")
    start = 0 if direction == "positive" else -steps_per_direction
    stop = 0 if direction == "negative" else steps_per_direction
    _check_budget(stop - start + 1, max_structures)
    _check_sampling_model(model)
    spectrum, directions, _ = _basis(
        model, modes, sparse, eigen_tolerance, max_iterations, spectrum
    )
    terminal = np.zeros(len(modes))
    if magnitude > 0:
        relative = weights / scale
        combined = relative @ directions.reshape(len(modes), -1)
        norm = np.linalg.norm(combined) / np.sqrt(model.n_nodes)
        if norm == 0 or not np.isfinite(norm):
            invalid("weights", "a finite nonzero combined direction")
        terminal = (relative / norm) * magnitude
    fractions = np.arange(start, stop + 1, dtype=float) / steps_per_direction
    coefficients = fractions[:, None] * terminal
    return _geometric_samples(
        model,
        spectrum,
        modes,
        directions,
        coefficients,
        output_selection=output_selection,
        reconstruction=reconstruction,
        interpolation_scope=interpolation_scope,
        interpolation_engine=interpolation_engine,
        interpolation_cache=interpolation_cache,
        operation="traverse_modes",
        design={
            "design": "traverse",
            "direction": direction,
            "weights": weights.tolist(),
            "amplitude_nm": magnitude,
            "steps_per_direction": steps_per_direction,
        },
    )
