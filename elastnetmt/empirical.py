"""Compare elastic predictions with observed structure ensembles."""

from collections.abc import Mapping
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import invalid
from ._private.network_analysis import (
    NetworkAnalysis,
    _prs_profiles,
    coordinate_digest,
    coordinates_axis,
    divide,
    write_result_archive,
)
from ._pyunitwizard import puw
from .directional import _aligned_target
from .dynamics import _orthonormal_subspace
from .springs import scalar

_SCHEMA = "elastnetmt.empirical_comparison@1"
_LAW_SCHEMA = "elastnetmt.spring_law_comparison@1"
_CARTESIAN_METRICS = ("profile_rmse", "rmsip", "captured_variance_fraction")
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
        return _profile_rmse(self.model_variance, self.observed_variance_nm2)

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
    observation = _observe(
        model, target_system, structure_indices, atom_map, alignment_nodes, axis
    )
    prediction = _predict(model, axis, n_modes)
    return _compare(model, axis, observation, prediction, n_components)


def _observe(model, target_system, structure_indices, atom_map, alignment_nodes, axis):
    aligned, mapped, context = _aligned_target(
        model, target_system, structure_indices, atom_map, alignment_nodes, axis
    )
    count = msm.get(aligned, n_structures=True)
    if count < 2:
        invalid("structure_indices", "at least two observed structures")
    coordinates = puw.get_value(
        msm.get(aligned, selection=mapped, coordinates=True), to_unit="nm"
    )
    # Compare coordinate ranges before centering. Repeated summation in PCA
    # can otherwise give identical observations a nonzero leading eigenvalue.
    resolution = 16 * np.finfo(coordinates.dtype).eps * np.max(np.abs(coordinates))
    spread = np.ptp(coordinates, axis=0)
    if np.max(spread) <= resolution:
        invalid(
            "target_system",
            "nonzero variance above alignment roundoff on the observed atom axis",
        )
    observation_digest = coordinate_digest(coordinates)
    del coordinates
    vectors, eigenvalues = msm.structure.principal_component_analysis(
        aligned, selection=mapped
    )
    values = np.asarray(puw.get_value(eigenvalues, to_unit="nm**2"), dtype=float)
    cutoff = max(
        max(vectors.shape) * np.finfo(float).eps * values[0],
        spread.size * resolution**2,
    )
    positive = values > cutoff
    values = values[positive]
    if not values.size:
        invalid("target_system", "nonzero variance on the aligned atom axis")
    # MolSysMT flattens x, y and z blocks. ENM factors are node-major.
    vectors = vectors[positive].reshape(-1, 3, len(axis)).transpose(0, 2, 1)
    observed = np.einsum("mnc,m,mnc->n", vectors, values, vectors)
    selected_structures = (
        structure_indices
        if isinstance(structure_indices, str)
        else np.atleast_1d(structure_indices).tolist()
    )
    context.update(
        structure_indices=selected_structures,
        n_structures=count,
        variance_cutoff_nm2=float(cutoff),
        aligned_coordinates_sha256_nm=observation_digest,
    )
    return mapped, values, vectors, observed, context


def _predict(model, axis, n_modes):
    factors, total = model._spectral_factors(n_modes)
    local = factors[coordinates_axis(axis, model._components)]
    predicted = (
        np.square(local).reshape(len(axis), model._components, -1).sum(axis=(1, 2))
    )
    if not np.any(predicted):
        invalid("nodes", "a nonzero model displacement on the comparison axis")
    basis = (
        _orthonormal_subspace(local)
        if model._components == 3
        else np.empty((3 * len(axis), 0))
    )
    return predicted, basis, factors.shape[1], total


def _profile_rmse(predicted, observed):
    return float(
        np.sqrt(np.mean((predicted / predicted.sum() - observed / observed.sum()) ** 2))
    )


def _subspace_overlap(values, vectors, basis, n_components):
    cosines = np.empty(0)
    observed_basis = vectors.reshape(len(values), -1).T
    captured = None
    components = min(n_components, len(values))
    if basis.shape[1]:
        projections = observed_basis.T @ basis
        cosines = np.clip(
            np.linalg.svd(projections[:components], compute_uv=False), 0, 1
        )
        captured = float(
            np.clip(
                np.dot(values / values.sum(), np.square(projections).sum(axis=1)), 0, 1
            )
        )
    return observed_basis, cosines, captured, components


def _compare(model, axis, observation, prediction, n_components):
    mapped, values, vectors, observed, context = observation
    predicted, basis, mode_count, total = prediction
    observed_basis, cosines, captured, components = _subspace_overlap(
        values, vectors, basis, n_components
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
            "n_modes": mode_count,
            "total_modes": total,
            "n_components": components,
            "captured_variance_fraction": captured,
        },
        model._credit(
            "compare_empirical_dynamics",
            "empirical_dynamics",
            f"molsysmt:{msm.__version__}",
        ),
    )


@dataclass(frozen=True)
class SpringLawComparison:
    """Dimensionless scores on replicate, model and observable axes."""

    scores: np.ndarray
    interval: np.ndarray | None
    atom_indices: np.ndarray
    parameters: dict
    attribution: dict

    @property
    def mean_difference(self):
        """Mean paired candidate-minus-baseline difference on each observable."""
        index = self.parameters["models"].index(self.parameters["baseline"])
        return (self.scores - self.scores[:, index : index + 1]).mean(axis=0)

    def save(self, path):
        """Store replicate scores, paired intervals, atom axes and provenance."""
        write_result_archive(
            path,
            {
                "schema": _LAW_SCHEMA,
                "unit": "dimensionless",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            scores=self.scores,
            atom_indices=self.atom_indices,
            interval=np.empty(0) if self.interval is None else self.interval,
        )

    @classmethod
    def load(cls, path):
        """Reopen a paired comparison with its original axes and provenance."""
        arrays, meta = read_numeric_archive(
            path, _LAW_SCHEMA, ("scores", "atom_indices", "interval")
        )
        params = meta.get("parameters", {})
        if not isinstance(params, dict):
            invalid("path", "recorded parameters for a paired comparison")
        scores, interval = arrays["scores"], arrays["interval"]
        axes = [params.get(key) for key in ("replicates", "models", "observables")]
        if (
            not all(
                isinstance(axis, list)
                and axis
                and all(isinstance(n, str) and n for n in axis)
                and len(set(axis)) == len(axis)
                for axis in axes
            )
            or meta.get("unit") != "dimensionless"
            or not isinstance(meta.get("attribution"), dict)
            or params.get("baseline") not in axes[1]
            or tuple(axes[2]) not in (_CARTESIAN_METRICS, _CARTESIAN_METRICS[:1])
            or scores.shape != tuple(map(len, axes))
            or scores.dtype.kind != "f"
            or not np.isfinite(scores).all()
            or np.any(scores < 0)
            or np.any(scores[..., 1:] > 1 + 4 * np.finfo(float).eps)
            or not isinstance(params.get("confidence"), (float, int))
            or not 0 < params["confidence"] < 1
            or len(axes[1]) < 2
            or interval.shape
            != ((2, *scores.shape[1:]) if scores.shape[0] > 1 else (0,))
            or interval.dtype.kind != "f"
            or not np.isfinite(interval).all()
            or (interval.size and np.any(interval[0] > interval[1]))
        ):
            invalid(
                "path",
                "paired replicate scores and intervals on the declared observable and model axes",
            )
        atoms = atom_axis(arrays["atom_indices"], np.iinfo(np.int64).max)
        return cls(
            scores,
            interval if interval.size else None,
            atoms,
            params,
            meta["attribution"],
        )


@signal(tags=["enm", "empirical", "comparison"])
@arg_digest()
def compare_spring_laws(
    models,
    replicates,
    *,
    atom_maps,
    baseline="uniform",
    nodes=None,
    alignment_nodes=None,
    n_modes="all",
    n_components=10,
    confidence=0.95,
    n_resamples=2000,
    seed=0,
    skip_digestion=False,
):
    """Compare named models against a baseline on independent observed ensembles.

    Provide models on the same ordered node axis and reference coordinates.
    Supply each independently obtained replicate and its reference-to-target
    atom map under the same name. MolSysMT aligns each ensemble and performs
    PCA once. Each replicate has equal weight. Percentile bootstrap intervals
    resample paired differences across replicates, irrespective of ensemble
    size. One replicate supplies scores with an undefined interval.
    """
    for name, items in (
        ("models", models),
        ("replicates", replicates),
        ("atom_maps", atom_maps),
    ):
        if (
            not isinstance(items, Mapping)
            or not items
            or not all(isinstance(k, str) and k.strip() for k in items)
        ):
            invalid(name, "a nonempty mapping with named entries")
    if baseline not in models or len(models) < 2 or set(replicates) != set(atom_maps):
        invalid(
            "models/replicates",
            "at least two models including the named baseline and one atom map per replicate",
        )
    confidence = scalar(confidence, "confidence")
    if not 0 < confidence < 1:
        invalid("confidence", "a confidence level strictly between zero and one")
    base = models[baseline]
    if not isinstance(base, NetworkAnalysis):
        invalid("baseline", "an elastic model on the reference node axis")
    axis = base._axis(nodes)
    predictions = []
    for model in models.values():
        if (
            not isinstance(model, NetworkAnalysis)
            or model._network.periodic
            or model._components != base._components
            or not np.array_equal(model.atom_indices, base.atom_indices)
            or not np.array_equal(model._coordinates(), base._coordinates())
        ):
            invalid(
                "models",
                "isolated models of matching dimensionality on the same reference coordinates and ordered atom axis",
            )
        predictions.append(_predict(model, axis, n_modes))
    metrics = _CARTESIAN_METRICS if base._components == 3 else _CARTESIAN_METRICS[:1]
    scores = np.empty((len(replicates), len(models), len(metrics)))
    observations = {}
    seen = set()
    for i, (name, system) in enumerate(replicates.items()):
        observation = _observe(
            base, system, "all", atom_maps[name], alignment_nodes, axis
        )
        context = observation[-1]
        digest = context["aligned_coordinates_sha256_nm"]
        if digest in seen:
            invalid(
                "replicates", "independent ensembles with distinct observed coordinates"
            )
        seen.add(digest)
        observations[name] = context
        _, values, vectors, observed, _ = observation
        for j, (predicted, basis, _, _) in enumerate(predictions):
            scores[i, j, 0] = _profile_rmse(predicted, observed)
            if base._components == 3:
                _, cosines, captured, _ = _subspace_overlap(
                    values, vectors, basis, n_components
                )
                scores[i, j, 1:] = np.sqrt(np.mean(cosines**2)), captured
    interval = None
    citations = ["empirical_dynamics", f"molsysmt:{msm.__version__}"]
    if len(replicates) > 1:
        citations.append("replicate_bootstrap")
        position = list(models).index(baseline)
        n = len(replicates)
        differences = (scores - scores[:, position : position + 1]).reshape(n, -1)
        bootstrap = np.empty((n_resamples, differences.shape[1]))
        rng = np.random.default_rng(seed)
        batch = max(1, 65536 // n)
        probabilities = np.full(n, 1.0 / n)
        for start in range(0, n_resamples, batch):
            sample = bootstrap[start : start + batch]
            counts = rng.multinomial(n, probabilities, size=len(sample))
            sample[:] = (counts @ differences) / n
        tail = (1 - confidence) / 2
        interval = np.quantile(bootstrap, [tail, 1.0 - tail], axis=0).reshape(
            2, *scores.shape[1:]
        )
    for model in models.values():
        citations.extend(model._citations())
    params = {
        "models": list(models),
        "replicates": list(replicates),
        "observables": list(metrics),
        "baseline": baseline,
        "model_parameters": {
            name: model._model_metadata() for name, model in models.items()
        },
        "observations": observations,
        "used_modes": {
            name: prediction[2]
            for name, prediction in zip(models, predictions, strict=True)
        },
        "available_modes": {
            name: prediction[3]
            for name, prediction in zip(models, predictions, strict=True)
        },
        "n_modes": n_modes,
        "n_components": n_components,
        "reference_coordinates_sha256_nm": coordinate_digest(base._coordinates()),
        "resampling_unit": "independent replicate",
        "confidence": confidence,
        "seed": seed,
        "n_resamples": n_resamples if interval is not None else 0,
    }
    return SpringLawComparison(
        scores,
        interval,
        base.atom_indices[axis].copy(),
        params,
        record("compare_spring_laws", citations),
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
    valid_counts counts finite observable values per window. An empty reference
    gives undefined relative errors and None for the converged window.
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
    factors, total = model._spectral_factors(int(windows[-1]), allow_split=True)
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
    output["valid_counts"] = {}
    for name in ("sensitivity", "fluctuations", "distance_variance", "pair_stiffness"):
        if name not in output:
            continue
        observable = output[name]
        valid = np.isfinite(observable)
        output["valid_counts"][name] = valid.sum(axis=1)
        if not valid[-1].any():
            output["relative_errors"][name] = np.full(len(windows), np.nan)
            output["converged_windows"][name] = None
            continue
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
