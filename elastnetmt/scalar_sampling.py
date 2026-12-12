"""Sample and map Gaussian network fields on one reference structure."""

from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking
from ._private.archive import (
    _coordinates_nm,
    read_snapshot_archive,
    write_snapshot_archive,
)
from ._private.arguments import invalid
from ._private.interpolation import interpolation_references, prepare_projection
from ._private.network_analysis import ReducedNetwork
from ._pyunitwizard import puw
from .dynamics import _mode_columns, _modeled_structure, _source_chemical_state
from .model import GaussianNetworkModel
from .sampling import _sampling_spectrum

_SCHEMA = "elastnetmt.scalar_mode_samples@1"
_ARRAYS = (
    "atom_indices",
    "mapped",
    "mode_indices",
    "mode_directions",
    "eigenvalues",
    "modal_coefficients",
    "fields",
)


@dataclass(frozen=True)
class ScalarField:
    """Scalar values on the returned MolSysMT reference structure's atom axis."""

    molecular_system: object
    atom_indices: np.ndarray
    mapped: np.ndarray
    values: object
    parameters: dict
    attribution: dict


@dataclass(frozen=True)
class ScalarModeSamples:
    """Dimensionless GNM fields with one sample per row and atom per column.

    The molecular system stores the single reference structure. Atom indices
    map its columns to the source system. ``mapped`` identifies columns
    copied from modeled nodes, recovered harmonically, or evaluated by LinDelInt.
    The rows of ``mode_directions`` are the original eigenvectors mapped to
    the output axis, preserving their spectral normalization.
    """

    molecular_system: object
    atom_indices: np.ndarray
    mapped: np.ndarray
    mode_indices: np.ndarray
    mode_directions: np.ndarray
    eigenvalues: np.ndarray
    modal_coefficients: np.ndarray
    fields: np.ndarray
    parameters: dict
    attribution: dict

    def __post_init__(self):
        for name in _ARRAYS:
            value = np.array(getattr(self, name), copy=True)
            value.flags.writeable = False
            object.__setattr__(self, name, value)

    @property
    def model_variance(self):
        """Analytic variance of the selected modes on each output atom."""
        factors = self.mode_directions / np.sqrt(self.eigenvalues[:, None])
        return np.einsum("mi,mi->i", factors, factors)

    def model_covariance(self):
        """Return the selected modes' analytic covariance on both output axes."""
        from . import _rust

        factors = self.mode_directions.T / np.sqrt(self.eigenvalues)
        return _rust.covariance(factors, factors)

    def save(self, path):
        """Save the reference, sampling axes, dimensionless fields and attribution."""
        _check_archive(self)
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": _SCHEMA,
                "unit": "dimensionless",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _ARRAYS},
        )

    @classmethod
    def load(cls, path):
        """Open a saved result without solving the model again."""
        reference, arrays, data = read_snapshot_archive(
            path, _SCHEMA, _ARRAYS, unit="dimensionless"
        )
        result = cls(
            reference,
            **arrays,
            parameters=data["parameters"],
            attribution=data["attribution"],
        )
        _check_archive(result)
        return result


def _check_archive(result):
    source_count = result.parameters.get("source_atom_count")
    for axis, bound in (
        (result.atom_indices, source_count),
        (result.mode_indices, None),
    ):
        if (
            axis.ndim != 1
            or not axis.size
            or axis.dtype.kind not in "iu"
            or np.any(axis < 0)
            or np.unique(axis).size != axis.size
            or (bound is not None and (type(bound) is not int or np.any(axis >= bound)))
        ):
            invalid("path", "unique, in-bounds scalar sampling axes")
    atoms, modes = len(result.atom_indices), len(result.mode_indices)
    samples = result.fields.shape[0] if result.fields.ndim == 2 else 0
    if (
        result.parameters.get("unit") != "dimensionless"
        or type(source_count) is not int
        or not 1 <= modes <= 3
        or not samples
        or result.mapped.shape != (atoms,)
        or result.mapped.dtype.kind != "b"
    ):
        invalid("path", "the recorded scalar sample dimensions and mapping")
    for data, shape in (
        (result.mode_directions, (modes, atoms)),
        (result.eigenvalues, (modes,)),
        (result.modal_coefficients, (samples, modes)),
        (result.fields, (samples, atoms)),
    ):
        if data.shape != shape or data.dtype.kind != "f" or not np.isfinite(data).all():
            invalid("path", "finite numerical data on the recorded scalar axes")
    if np.any(result.eigenvalues <= 0):
        invalid("path", "positive eigenvalues for the recorded scalar modes")
    reference = _coordinates_nm(result.molecular_system)
    if (
        reference.shape != (1, atoms, 3)
        or not np.isfinite(reference).all()
        or _source_chemical_state(result.molecular_system)
        != result.parameters.get("source_chemical_state_index")
    ):
        invalid("path", "the recorded reference structure and chemical state")


def _check_model(model):
    if (
        type(model) not in (GaussianNetworkModel, ReducedNetwork)
        or model._components != 1
    ):
        invalid("model", "a GNM or a scalar GNM reduction")


def _project_fields(model, fields, selection, scope, engine, *, lift_environment=False):
    system = model.molecular_system
    if selection is None:
        atoms = model.atom_indices.copy()
        reference = _modeled_structure(model)
    else:
        atoms = np.unique(
            msm.select(system, selection=selection, syntax=model._input_syntax)
        )
        if not atoms.size:
            invalid("output_selection", "one or more reference atoms")
        reference = msm.extract(system, selection=atoms, structure_indices=0)
    source_coordinates = _coordinates_nm(system)[0]
    anchors = model.atom_indices
    nodes = source_coordinates[anchors]
    if not np.allclose(nodes, model._coordinates(), rtol=1e-12, atol=1e-12):
        invalid("model", "reference coordinates consistent with the scalar network")

    recovered = []
    if lift_environment and type(model) is ReducedNetwork:
        environment = model.environment_atom_indices
        recovered = environment[np.isin(environment, atoms)].tolist()
        transform = model._environment_transform
        if recovered and transform is None:
            invalid(
                "output_selection",
                "retain_environment=True on the scalar reduction to recover environment nodes",
            )
        if (
            transform is not None
            and len(environment)
            and np.any(~np.isin(atoms, anchors))
        ):
            if not np.allclose(
                source_coordinates[environment],
                model._environment_coordinates,
                rtol=1e-12,
                atol=1e-12,
            ):
                invalid(
                    "model",
                    "environment coordinates consistent with the scalar network",
                )
            fields = np.concatenate((fields, (fields @ transform.T)), axis=1)
            anchors = np.concatenate((anchors, environment))
            nodes = source_coordinates[anchors]

    state = _source_chemical_state(reference)
    projection = prepare_projection(
        system,
        anchors,
        atoms,
        scope,
        chemical_state="reference" if state is None else state,
    )
    values, executed = projection.apply(
        nodes, fields.T, _coordinates_nm(reference)[0], engine
    )
    mapped = np.zeros(len(atoms), dtype=bool)
    mapped[projection.anchor_targets] = True
    for _, positions in projection.groups:
        mapped[positions] = True
    return (
        reference,
        atoms,
        mapped,
        values.T,
        {
            "source_structure_index": model._input_structure_index,
            "source_chemical_state_index": state,
            "source_atom_count": len(source_coordinates),
            "source_node_atom_indices": model.atom_indices.tolist(),
            "interpolation_scope": scope,
            "interpolation_engine": executed,
            "recovered_environment_atom_indices": recovered,
        },
    )


@signal(tags=["enm", "sampling", "scalar"])
@arg_digest()
def sample_scalar_modes(
    model,
    modes,
    modal_coefficients=None,
    *,
    n_samples=None,
    seed=0,
    max_samples=4096,
    output_selection=None,
    interpolation_scope="global",
    interpolation_engine="vectorized",
    sparse=False,
    spectrum=None,
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Sample one to three positive GNM modes as fields on a reference structure.

    Explicit dimensionless ``modal_coefficients`` have one column per mode.
    A vector is one mixture for several modes or a series for a single mode.
    Otherwise draw independent zero-mean Gaussians of variance 1/eigenvalue,
    with ``n_samples`` defaulting to 128. The original mode normalization sets
    the field scale. The output reference contains the selected atoms, which
    default to the modeled nodes in their original order. A scalar reduction
    with ``retain_environment=True`` can harmonically recover environment nodes.
    Use ``sparse=True`` for a certified low-mode window of an ordinary GNM.
    Pass ``spectrum`` to reuse a certified window of the same model.
    """
    _check_model(model)
    indices = np.asarray(modes, dtype=int)
    ceiling = max(indices) + 1
    if ceiling > model.n_nodes:
        invalid("modes", "indices within the positive scalar spectrum")
    if modal_coefficients is None:
        count = 128 if n_samples is None else n_samples
    else:
        if n_samples is not None:
            invalid(
                "n_samples", "Gaussian sampling without explicit modal coefficients"
            )
        modal_coefficients = np.atleast_1d(modal_coefficients)
        if modal_coefficients.ndim == 1:
            modal_coefficients = (
                modal_coefficients[:, None]
                if len(indices) == 1
                else modal_coefficients[None, :]
            )
        if modal_coefficients.ndim != 2 or modal_coefficients.shape[1] != len(indices):
            invalid("modal_coefficients", "one column per selected mode")
        count = len(modal_coefficients)
    if count > max_samples:
        invalid("max_samples", f"at least {count} for the requested sampling design")

    spectrum = _sampling_spectrum(model, spectrum, sparse)
    with _without_tracking():
        if sparse:
            if type(model) is not GaussianNetworkModel:
                invalid("sparse", "an ordinary GNM for a sparse scalar mode window")
            spectrum = model.get_low_modes(
                ceiling, eigen_tolerance=eigen_tolerance, max_iterations=max_iterations
            )
        modes_by_column, eigenvalues = _mode_columns(spectrum, ceiling, individual=True)
    if len(eigenvalues) < ceiling:
        invalid("modes", f"indices smaller than {len(eigenvalues)}")
    eigenvalues = eigenvalues[indices]
    reference, atoms, mapped, directions, settings = _project_fields(
        model,
        modes_by_column[:, indices].T,
        output_selection,
        interpolation_scope,
        interpolation_engine,
        lift_environment=True,
    )
    design = {"design": "explicit"}
    if modal_coefficients is None:
        rng = np.random.Generator(np.random.PCG64(seed))
        modal_coefficients = rng.standard_normal((count, len(indices))) / np.sqrt(
            eigenvalues
        )
        design = {"design": "gaussian", "seed": seed, "random_bit_generator": "PCG64"}
    with np.errstate(over="ignore", invalid="ignore"):
        fields = modal_coefficients @ directions
    if not np.isfinite(fields).all():
        invalid("modal_coefficients", "projected fields within numerical range")
    metadata = spectrum._model_metadata()
    metadata.pop("source_frame", None)
    return ScalarModeSamples(
        reference,
        atoms,
        mapped,
        indices,
        directions,
        eigenvalues,
        modal_coefficients,
        fields,
        {**settings, **design, "model": metadata, "unit": "dimensionless"},
        spectrum._credit(
            "sample_scalar_modes",
            *interpolation_references(settings["interpolation_engine"]),
        ),
    )


@signal(tags=["enm", "interpolation", "scalar"])
@arg_digest()
def interpolate_scalar_field(
    model,
    scalar_values,
    *,
    output_selection=None,
    interpolation_scope="global",
    interpolation_engine="vectorized",
    skip_digestion=False,
):
    """Interpolate precomputed node values, preserving their units if supplied.

    Supply a vector in model node order, or a matrix with one field per row.
    For covariance-derived variances, use the modal factors first and evaluate
    ``model_variance`` on the sampling result. This operation interpolates
    the supplied values directly. Unassigned atoms have ``mapped=False`` and
    store zero. The default output contains only the modeled nodes.
    """
    _check_model(model)
    values, unit = scalar_values
    if values.ndim not in (1, 2) or values.shape[-1] != model.n_nodes:
        invalid("scalar_values", "one value per model node in each field")
    reference, atoms, mapped, projected, settings = _project_fields(
        model,
        np.atleast_2d(values),
        output_selection,
        interpolation_scope,
        interpolation_engine,
    )
    if values.ndim == 1:
        projected = projected[0]
    if unit is not None:
        projected = puw.quantity(projected, unit)
    return ScalarField(
        reference,
        atoms,
        mapped,
        projected,
        {**settings, "unit": "dimensionless" if unit is None else str(unit)},
        model._credit(
            "interpolate_scalar_field",
            *interpolation_references(settings["interpolation_engine"]),
        ),
    )


@signal(tags=["enm", "covariance", "scalar"])
@arg_digest()
def project_scalar_fluctuations(
    model,
    *,
    n_modes="all",
    output_selection=None,
    interpolation_scope="global",
    interpolation_engine="vectorized",
    skip_digestion=False,
):
    """Project the GNM covariance factors and return their output variances.

    By default use the entire positive spectrum. A positive integer selects
    that many lowest positive modes. The returned values are dimensionless,
    with the same normalization as ``model.get_fluctuations()``. A scalar
    reduction can recover environment values using its retained response map.
    """
    _check_model(model)
    with _without_tracking():
        factors, _ = model._spectral_factors(n_modes)
    reference, atoms, mapped, projected, settings = _project_fields(
        model,
        factors.T,
        output_selection,
        interpolation_scope,
        interpolation_engine,
        lift_environment=True,
    )
    variances = np.einsum("mi,mi->i", projected, projected)
    if not np.isfinite(variances).all():
        invalid("n_modes", "projected fluctuations within numerical range")
    return ScalarField(
        reference,
        atoms,
        mapped,
        variances,
        {**settings, "unit": "dimensionless", "n_modes": factors.shape[1]},
        model._credit(
            "project_scalar_fluctuations",
            *interpolation_references(settings["interpolation_engine"]),
        ),
    )
