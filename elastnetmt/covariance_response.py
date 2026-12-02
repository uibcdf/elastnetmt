"""Perturbation response from an observed displacement covariance."""

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.arguments import QuantityArgumentError, invalid
from ._private.engines import diagonalize_rust
from ._private.network_analysis import (
    NetworkAnalysis,
    PerturbationResponse,
    _prs_profiles,
    coordinates_axis,
    divide,
    positions,
)
from ._pyunitwizard import puw
from .empirical import _observe

_GAS_CONSTANT_KJ = 0.00831446261815324
_PSD_TOL = 32 * np.finfo(float).eps


def _external_factors(covariance, atom_indices, layout, pca_vectors):
    axis = positions(atom_indices, "atom_indices")
    if (
        not isinstance(axis, np.ndarray)
        or not len(axis)
        or np.any(axis < 0)
        or np.unique(axis).size != len(axis)
    ):
        invalid("atom_indices", "distinct, nonnegative original atom indices")
    if layout not in ("node-major", "component-major", "scalar"):
        invalid("layout", "node-major, component-major or scalar")
    components = 1 if layout == "scalar" else 3
    dimension = len(axis) * components
    try:
        matrix = np.asarray(
            puw.get_value(
                puw.ensure_quantity(covariance, standardized=False), to_unit="nm**2"
            )
        )
    except (QuantityArgumentError, TypeError, ValueError):
        invalid(
            "covariance", "a matrix or array of eigenvalues in squared length units"
        )
    if matrix.dtype.kind not in "iuf" or not np.isfinite(matrix).all():
        invalid("covariance", "finite real squared displacement values")
    matrix = matrix.astype(float, copy=False)
    if pca_vectors is None:
        if matrix.shape != (dimension, dimension):
            invalid(
                "covariance",
                f"a ({dimension}, {dimension}) covariance on the declared atom axis",
            )
        scale = np.max(np.abs(matrix))
        if np.max(np.abs(matrix - matrix.T)) > _PSD_TOL * dimension * scale:
            invalid("covariance", "a symmetric displacement covariance")
        values, vectors = diagonalize_rust(matrix * 0.5 + matrix.T * 0.5)
        values, vectors = values[::-1], vectors[:, ::-1].T
    else:
        vectors = np.asarray(pca_vectors)
        if (
            matrix.ndim != 1
            or not matrix.size
            or vectors.shape != (len(matrix), dimension)
            or vectors.dtype.kind not in "iuf"
            or not np.isfinite(vectors).all()
        ):
            invalid(
                "pca_vectors",
                "finite PCA vectors as rows on the declared atom and mode axes",
            )
        vectors = vectors.astype(float, copy=False)
        if not np.allclose(
            vectors @ vectors.T, np.eye(len(vectors)), atol=1e-8, rtol=0
        ):
            invalid("pca_vectors", "orthonormal PCA vectors")
        order = np.argsort(-matrix, kind="stable")
        values, vectors = matrix[order], vectors[order]
    tolerance = _PSD_TOL * dimension * float(np.max(np.abs(values)))
    if np.any(values < -tolerance):
        invalid("covariance", "a positive semidefinite displacement covariance")
    positive = values > tolerance
    vectors = vectors[positive]
    if layout == "component-major":
        vectors = (
            vectors.reshape(len(vectors), 3, len(axis))
            .transpose(0, 2, 1)
            .reshape(len(vectors), dimension)
        )
    return axis, components, values[positive], vectors, tolerance


def _selected_axis(indices, count, name):
    if indices is None:
        return np.arange(count, dtype=np.int64)
    axis = positions(indices, name)
    if (
        not isinstance(axis, np.ndarray)
        or not len(axis)
        or (axis < 0).any()
        or (axis >= count).any()
        or np.unique(axis).size != len(axis)
    ):
        invalid(name, "distinct positions on the declared covariance atom axis")
    return axis


def _factor_window(values, vectors, n_modes, tolerance):
    rank = len(values)
    count = rank if n_modes == "all" else n_modes
    if count > rank:
        invalid("n_modes", f"at most {rank} positive covariance modes")
    if 0 < count < rank and values[count - 1] - values[count] <= tolerance:
        invalid(
            "n_modes",
            f"a window including the degenerate group at positions {count - 1} and {count}",
        )
    return np.ascontiguousarray(vectors[:count].T * np.sqrt(values[:count]))


def _covariance_prs(
    axis, components, factors, rank, sources, receivers, normalize, metadata, credit
):
    from . import _rust

    source = _selected_axis(sources, len(axis), "sources")
    receiver = _selected_axis(receivers, len(axis), "receivers")
    if factors.shape[1]:
        raw, self_response = _rust.prs_blocks(
            factors[coordinates_axis(source, components)],
            factors[coordinates_axis(receiver, components)],
            components,
        )
    else:
        raw = np.zeros((len(source), len(receiver)))
        self_response = np.zeros(len(source))
    matrix = divide(raw, self_response[:, None]) if normalize else raw.copy()
    effectiveness, sensitivity = _prs_profiles(matrix, source, receiver)
    return PerturbationResponse(
        raw,
        matrix,
        axis[source],
        axis[receiver],
        effectiveness,
        sensitivity,
        factors.shape[1],
        rank,
        normalize,
        credit,
        {
            **metadata,
            "type": "External displacement covariance",
            "covariance_unit": "nm**2",
            "raw_unit": "nm**4",
            "response_unit": "dimensionless" if normalize else "nm**4",
            "original_atom_indices": axis.tolist(),
            "components": components,
        },
    )


@signal(tags=["enm", "response", "empirical"])
@arg_digest()
def prs_from_covariance(
    covariance,
    *,
    atom_indices,
    layout,
    alignment,
    pca_vectors=None,
    sources=None,
    receivers=None,
    n_modes="all",
    normalize=True,
    observation=None,
):
    """Compute isotropic PRS from a Cartesian covariance or a PCA eigensystem.

    Give the covariance or PCA eigenvalues with squared length units and
    declare the original atom axis, coordinate layout, and alignment convention.
    PCA vectors are normalized rows. With layout='scalar', also name the
    scalar displacement observable. Sources and receivers are local node
    positions. Raw mean-square responses are in nm⁴.
    """
    axis, components, values, vectors, tolerance = _external_factors(
        covariance, atom_indices, layout, pca_vectors
    )
    if components == 1 and not observation:
        invalid("observation", "a named scalar displacement observable")
    factors = _factor_window(values, vectors, n_modes, tolerance)
    return _covariance_prs(
        axis,
        components,
        factors,
        len(values),
        sources,
        receivers,
        normalize,
        {
            "alignment": alignment,
            "layout": layout,
            "variance_cutoff_nm2": tolerance,
            "observation": observation,
        },
        record("prs_from_covariance", ["PRS"]),
    )


@signal(tags=["enm", "response", "empirical"])
@arg_digest()
def prs_from_ensemble(
    model,
    target_system,
    *,
    atom_map,
    nodes=None,
    alignment_nodes=None,
    structure_indices="all",
    sources=None,
    receivers=None,
    n_modes="all",
    normalize=True,
):
    """Align observed structures and compute Cartesian PRS using MolSysMT PCA.

    Atom-map keys index the reference system and values index the observed
    system. Source and receiver positions refer to the selected reference
    nodes after applying nodes, and the result retains both original atom maps.
    """
    if not isinstance(model, NetworkAnalysis) or model._network.periodic:
        invalid("model", "an isolated reference network")
    axis = model._axis(nodes)
    _, values, vectors, _, context = _observe(
        model, target_system, structure_indices, atom_map, alignment_nodes, axis
    )
    factors = _factor_window(
        values,
        vectors.reshape(len(values), -1),
        n_modes,
        context["variance_cutoff_nm2"],
    )
    return _covariance_prs(
        model.atom_indices[axis],
        3,
        factors,
        len(values),
        sources,
        receivers,
        normalize,
        {
            **context,
            "layout": "node-major",
            "source_frame": model._input_structure_index,
        },
        record("prs_from_ensemble", ["PRS", f"molsysmt:{msm.__version__}"]),
    )


@signal(tags=["enm", "response", "empirical"])
@arg_digest()
def covariance_force_response(
    covariance,
    forces,
    temperature,
    *,
    atom_indices,
    layout,
    pca_vectors=None,
    sources=None,
    receivers=None,
    n_modes="all",
):
    """Return the equilibrium mean Cartesian displacement C f/(RT), in nm.

    Forces are an (n_sources, 3) quantity in molar force units. The atom
    mapping and coordinate layout have the same meaning as prs_from_covariance.
    """
    from . import _rust

    axis, components, values, vectors, tolerance = _external_factors(
        covariance, atom_indices, layout, pca_vectors
    )
    if components != 3:
        invalid("layout", "a Cartesian covariance for molar forces")
    factors = _factor_window(values, vectors, n_modes, tolerance)
    source = _selected_axis(sources, len(axis), "sources")
    receiver = _selected_axis(receivers, len(axis), "receivers")
    try:
        temperature_k = float(
            puw.get_value(
                puw.ensure_quantity(temperature, standardized=False), to_unit="K"
            )
        )
        force = np.asarray(
            puw.get_value(
                puw.ensure_quantity(forces, standardized=False), to_unit="kJ/(mol*nm)"
            )
        )
    except (QuantityArgumentError, TypeError, ValueError):
        invalid(
            "forces/temperature",
            "Cartesian molar forces and a positive absolute temperature",
        )
    if (
        temperature_k <= 0
        or not np.isfinite(temperature_k)
        or force.shape != (len(source), 3)
        or not np.isfinite(force).all()
    ):
        invalid(
            "forces/temperature",
            "finite Cartesian molar forces and a positive absolute temperature",
        )
    full = np.zeros((3 * len(axis), 1))
    full[coordinates_axis(source, 3), 0] = force.ravel() / (
        _GAS_CONSTANT_KJ * temperature_k
    )
    result = _rust.force_response(factors, full) if factors.shape[1] else full * 0
    record("covariance_force_response", ["PRS"])
    return puw.quantity(result[coordinates_axis(receiver, 3), 0].reshape(-1, 3), "nm")
