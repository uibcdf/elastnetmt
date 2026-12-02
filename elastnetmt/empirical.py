"""Compare elastic predictions with observed structure ensembles."""

from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import invalid
from ._private.network_analysis import (
    NetworkAnalysis,
    _prs_profiles,
    coordinates_axis,
    divide,
    write_result_archive,
)
from ._pyunitwizard import puw
from .directional import _aligned_target
from .dynamics import _orthonormal_subspace
from .springs import scalar

_SCHEMA = "elastnetmt.empirical_comparison@1"
_FIELDS = (
    "atom_indices",
    "target_atom_indices",
    "model_variance",
    "observed_variance_nm2",
    "principal_cosines",
    "observed_eigenvalues_nm2",
    "model_basis",
    "observed_basis",
)


@dataclass(frozen=True)
class EmpiricalComparison:
    """Mapped fluctuation profiles and optional Cartesian subspace quantities."""

    atom_indices: np.ndarray
    target_atom_indices: np.ndarray
    model_variance: np.ndarray
    observed_variance_nm2: np.ndarray
    principal_cosines: np.ndarray
    observed_eigenvalues_nm2: np.ndarray
    model_basis: np.ndarray
    observed_basis: np.ndarray
    parameters: dict
    attribution: dict

    @property
    def rmsip(self):
        """Subspace overlap for the recorded Cartesian mode windows."""
        return (
            float(np.sqrt(np.mean(self.principal_cosines**2)))
            if self.principal_cosines.size
            else None
        )

    @property
    def observed_variance(self):
        """Observed mean-square displacement per atom."""
        return puw.quantity(self.observed_variance_nm2, "nm**2")

    @property
    def principal_angles(self):
        """Principal angles between the recorded Cartesian subspaces."""
        return puw.quantity(np.arccos(self.principal_cosines), "rad")

    @property
    def profile_rmse(self):
        """RMSE between unit-sum node fluctuation profiles."""
        predicted = self.model_variance / self.model_variance.sum()
        observed = self.observed_variance_nm2 / self.observed_variance_nm2.sum()
        return float(np.sqrt(np.mean((predicted - observed) ** 2)))

    def save(self, path):
        """Store both atom axes, quantities and detached provenance."""
        write_result_archive(
            path,
            {
                "schema": _SCHEMA,
                "observed_unit": "nm**2",
                "model_unit": "normalized spring units",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _FIELDS},
        )

    @classmethod
    def load(cls, path):
        """Read a recorded empirical comparison with explicit units."""
        arrays, metadata = read_numeric_archive(path, _SCHEMA, _FIELDS)
        for name in _FIELDS[:2]:
            atom_axis(arrays[name], np.iinfo(np.int64).max)
        size = len(arrays["atom_indices"])
        if (
            metadata.get("observed_unit") != "nm**2"
            or metadata.get("model_unit") != "normalized spring units"
            or not isinstance(metadata.get("parameters"), dict)
            or not isinstance(metadata.get("attribution"), dict)
            or any(arrays[name].shape != (size,) for name in _FIELDS[1:4])
            or any(
                arrays[name].ndim != 1
                or arrays[name].dtype.kind != "f"
                or not np.isfinite(arrays[name]).all()
                or np.any(arrays[name] < 0)
                for name in _FIELDS[2:6]
            )
            or any(
                arrays[name].ndim != 2
                or arrays[name].shape[0] != 3 * size
                or arrays[name].dtype.kind != "f"
                or not np.isfinite(arrays[name]).all()
                for name in ("model_basis", "observed_basis")
            )
            or arrays["observed_basis"].shape[1]
            != len(arrays["observed_eigenvalues_nm2"])
            or np.any(arrays["principal_cosines"] > 1)
            or np.any([arrays[name].sum() <= 0 for name in _FIELDS[2:4]])
        ):
            invalid("path", "mapped empirical arrays with their original units")
        return cls(
            **arrays,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )


@signal(tags=["enm", "empirical"])
@arg_digest()
def compare_empirical_dynamics(
    model,
    target_system,
    *,
    atom_map,
    nodes=None,
    alignment_nodes=None,
    structure_indices="all",
    n_modes="all",
    n_components=10,
    skip_digestion=False,
):
    """Align and compare an ensemble using MolSysMT's population PCA.

    Atom-map keys index the reference system and values index the ensemble.
    ANM compares modes in a shared Cartesian metric; GNM compares scalar
    fluctuation profiles. The archive keeps empirical variances in nm² and
    modeled variances in normalized spring units.
    """
    if not isinstance(model, NetworkAnalysis) or model._network.periodic:
        invalid("model", "an isolated network or its solved mode window")
    axis = model._axis(nodes)
    aligned, mapped, context = _aligned_target(
        model, target_system, structure_indices, atom_map, alignment_nodes, axis
    )
    count = msm.get(aligned, n_structures=True)
    if count < 2:
        invalid("structure_indices", "at least two observed structures")
    vectors, eigenvalues = msm.structure.principal_component_analysis(
        aligned, selection=mapped
    )
    values = np.asarray(puw.get_value(eigenvalues, to_unit="nm**2"), dtype=float)
    cutoff = max(vectors.shape) * np.finfo(float).eps * values[0]
    positive = values > cutoff
    values = values[positive]
    if not values.size:
        invalid("target_system", "nonzero variance on the aligned atom axis")
    # MolSysMT flattens x, y and z blocks. ENM factors are node-major.
    vectors = vectors[positive].reshape(-1, 3, len(axis)).transpose(0, 2, 1)
    observed = np.einsum("mnc,m,mnc->n", vectors, values, vectors)
    factors, total = model._spectral_factors(n_modes)
    local = factors[coordinates_axis(axis, model._components)]
    predicted = (
        np.square(local).reshape(len(axis), model._components, -1).sum(axis=(1, 2))
    )
    if not np.any(predicted):
        invalid("nodes", "a nonzero model displacement on the comparison axis")
    cosines = np.empty(0)
    basis = np.empty((3 * len(axis), 0))
    observed_basis = vectors.reshape(len(values), -1).T
    captured = None
    components = min(n_components, len(values))
    if model._components == 3:
        basis = _orthonormal_subspace(local)
        projections = observed_basis.T @ basis
        cosines = np.clip(
            np.linalg.svd(projections[:components], compute_uv=False), 0, 1
        )
        captured = float(
            np.clip(
                np.dot(values / values.sum(), np.square(projections).sum(axis=1)), 0, 1
            )
        )
    selected_structures = (
        structure_indices
        if isinstance(structure_indices, str)
        else np.atleast_1d(structure_indices).tolist()
    )
    return EmpiricalComparison(
        model.atom_indices[axis],
        mapped,
        predicted,
        observed,
        cosines,
        values,
        basis,
        observed_basis,
        {
            **context,
            "model": model._model_metadata(),
            "n_modes": factors.shape[1],
            "total_modes": total,
            "structure_indices": selected_structures,
            "n_structures": count,
            "n_components": components,
            "captured_variance_fraction": captured,
        },
        model._credit(
            "compare_empirical_dynamics",
            "empirical_dynamics",
            f"molsysmt:{msm.__version__}",
        ),
    )


@signal(tags=["enm", "spectral", "convergence"])
@arg_digest()
def mode_convergence(
    model,
    mode_windows,
    *,
    sources=None,
    receivers=None,
    pairs=None,
    relative_tolerance=0.05,
    skip_digestion=False,
):
    """Evaluate observables in nested windows of an existing spectral basis.

    Return normalized PRS sensitivity, node fluctuations, and optional
    longitudinal pair variance and inverse compliance. Each array leads
    with the supplied increasing positive mode-window axis. Report each
    observable's first window after which relative vector RMSE stays within
    tolerance of the final window, and flag splits of near-degenerate modes.
    """
    from . import _rust

    windows = np.asarray(mode_windows)
    tolerance = scalar(relative_tolerance, "relative_tolerance")
    if tolerance < 0:
        invalid("relative_tolerance", "a finite nonnegative relative error")
    if (
        windows.ndim != 1
        or windows.dtype.kind not in "iu"
        or not windows.size
        or windows[0] < 1
        or np.any(windows[1:] <= windows[:-1])
    ):
        invalid("mode_windows", "strictly increasing positive mode counts")
    if not isinstance(model, NetworkAnalysis):
        invalid("model", "an elastic network or its solved mode window")
    source, receiver = (
        model._axis(sources, "sources"),
        model._axis(receivers, "receivers"),
    )
    factors, total = model._spectral_factors(int(windows[-1]))
    components = model._components
    left, right = (
        factors[coordinates_axis(axis, components)] for axis in (source, receiver)
    )
    source_atoms, receiver_atoms = (
        model.atom_indices[source],
        model.atom_indices[receiver],
    )
    sensitivity, fluctuations, distances = [], [], []
    for count in windows:
        raw, diagonal = _rust.prs_blocks(left[:, :count], right[:, :count], components)
        sensitivity.append(
            _prs_profiles(divide(raw, diagonal[:, None]), source_atoms, receiver_atoms)[
                1
            ]
        )
        fluctuations.append(
            np.square(right[:, :count])
            .reshape(len(receiver), components, count)
            .sum(axis=(1, 2))
        )
        if pairs is not None:
            distances.append(
                model._distance_fluctuations(pairs, None, factors=factors[:, :count])
            )
    output = {
        "mode_windows": windows.copy(),
        "total_modes": total,
        "source_atoms": source_atoms,
        "receiver_atoms": receiver_atoms,
        "sensitivity": np.asarray(sensitivity),
        "fluctuations": np.asarray(fluctuations),
        "parameters": {
            "model": model._model_metadata(),
            "unit": "normalized spring units",
            "relative_tolerance": tolerance,
            "reference_window": int(windows[-1]),
            "reference_is_complete": bool(windows[-1] == total),
        },
        "attribution": model._credit("mode_convergence", "PRS"),
    }
    if pairs is not None:
        output["pair_atoms"] = model.atom_indices[np.asarray(pairs)]
        output["distance_variance"] = np.asarray(distances)
        output["pair_stiffness"] = np.divide(
            1.0,
            distances,
            out=np.full_like(distances, np.inf),
            where=np.asarray(distances) > 0,
        )
    values = model._eigenvalues[model._eigenvalues > 0]
    output["near_degenerate_boundary"] = [
        bool(np.isclose(values[count - 1], values[count], rtol=1e-7, atol=0.0))
        if count < len(values)
        else False
        if count == total
        else None
        for count in windows
    ]
    output["relative_errors"] = {}
    output["converged_windows"] = {}
    for name in ("sensitivity", "fluctuations", "distance_variance", "pair_stiffness"):
        if name not in output:
            continue
        observable = output[name]
        valid = np.isfinite(observable)
        same_validity = np.all(valid == valid[-1], axis=1)
        finite = np.where(valid, observable, 0)
        scale = np.max(np.abs(finite[-1]), initial=0)
        if scale > 0:
            finite = finite / scale
        norm = np.linalg.norm(finite[-1])
        delta = np.linalg.norm(finite - finite[-1], axis=1)
        errors = np.where(same_validity, delta / (norm or 1.0), np.inf)
        if norm == 0:
            errors[errors > 0] = np.inf
        sustained = np.logical_and.accumulate((errors <= tolerance)[::-1])[::-1]
        output["relative_errors"][name] = errors
        output["converged_windows"][name] = int(windows[np.argmax(sustained)])
    return output
