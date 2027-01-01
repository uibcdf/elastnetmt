"""Compare measured B factors with scalar or Cartesian site fluctuations."""

from copy import copy
from dataclasses import dataclass
from os import PathLike

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import NumericResultArchive, atom_axis, numeric_digest
from ._private.arguments import invalid
from ._private.b_factors import (
    _constant,
    _pearson,
    experimental_profile,
    fit_profiles,
    validate_profile,
)
from ._private.network_analysis import checked_node_order
from ._pyunitwizard import puw
from .model import AnisotropicNetworkModel, GaussianNetworkModel
from .partner_effects import _check_law

_OBSERVATIONS = ("node", "group_heavy_mean")


def _observations(model, atoms, observation):
    system = model.molecular_system
    if observation == "node":
        members, inverse = np.unique(atoms, return_inverse=True)
    else:
        groups = np.asarray(msm.get(system, element="atom", group_index=True))
        selected = groups[atoms]
        if np.unique(selected).size != len(atoms):
            invalid("nodes", "one representative per group for a heavy-atom mean")
        heavy = np.asarray(
            msm.select(system, selection='atom_type != "H" and atom_type != "D"'),
            dtype=int,
        )
        members = np.sort(heavy[np.isin(groups[heavy], selected)])
        ordered, inverse = np.unique(selected, return_inverse=True)
        bins = np.searchsorted(ordered, groups[members])
        counts = np.bincount(bins, minlength=len(selected))
        if not counts.all():
            invalid("nodes", "at least one heavy atom per selected group")
    values = experimental_profile(
        msm.get(
            system,
            element="atom",
            selection=members,
            structure_indices=0,
            b_factor=True,
        ),
        n_nodes=len(members),
    )
    if observation == "node":
        return values[inverse], np.ones(len(atoms), dtype=int)
    means = np.bincount(bins, weights=values / counts[bins])
    return means[inverse], counts[inverse]


class _Profile(NumericResultArchive):
    @property
    def predictor(self):
        """Spectral fluctuations or reciprocal incident spring weight."""
        return self.parameters.get("predictor", "spectral")

    @property
    def structure_index(self):
        """Structure used for the model."""
        return self.parameters["model"]["source_frame"]

    @property
    def scale(self):
        """Applied scale in square angstroms per unit fluctuation."""
        return puw.quantity(self.parameters["scale_angstrom2"], "angstrom**2")

    @property
    def predicted(self):
        """Predicted B factors as a square-length quantity."""
        return self.scale * self.fluctuations

    def _digest(self):
        arrays = {f.name: getattr(self, f.name) for f in self._numeric_fields()}
        meta = {key: v for key, v in self.parameters.items() if key != "digest"}
        return numeric_digest([meta, self.attribution], arrays)

    def _check_archive(self):
        p = self.parameters
        model = p.get("model")
        observation = p.get("observation")
        n_modes = p.get("n_modes")
        source = p.get("scale_source_digest")
        scale = p.get("scale_angstrom2")
        atoms = atom_axis(self.atom_indices)
        if (
            not isinstance(model, dict)
            or model.get("type")
            not in ("GaussianNetworkModel", "AnisotropicNetworkModel")
            or model.get("boundary") != "isolated"
            or not isinstance(model.get("cutoff"), dict)
            or not isinstance(model.get("spring"), dict)
            or not isinstance(model["spring"].get("kind"), str)
            or not isinstance(model.get("node_map"), dict)
            or type(model.get("source_frame")) is not int
            or model["source_frame"] < 0
            or not np.isin(atoms, atom_axis(model["node_map"].get("atom_index"))).all()
            or any(
                values is not None
                and (
                    not isinstance(values, list)
                    or len(values) != len(model["node_map"]["atom_index"])
                )
                for values in model["node_map"].values()
            )
            or observation not in _OBSERVATIONS
            or (n_modes != "all" and (type(n_modes) is not int or n_modes < 1))
            or self.attribution.get("operation") != self._operation
            or self.predictor not in ("spectral", "inverse_degree")
            or (self.predictor == "inverse_degree" and n_modes != "all")
            or "scale_source_digest" not in p
            or (
                source is not None
                and (
                    not isinstance(source, str)
                    or len(source) != 64
                    or any(c not in "0123456789abcdef" for c in source)
                )
            )
            or type(scale) is not float
            or not np.isfinite(scale)
            or scale <= 0
            or self.fluctuations.shape != atoms.shape
            or self.fluctuations.dtype.kind != "f"
            or not np.isfinite(self.fluctuations).all()
            or (self.fluctuations < 0).any()
        ):
            invalid(
                "path",
                "an isolated model, finite site estimates and a positive calibration",
            )
        with np.errstate(over="ignore"):
            if not np.isfinite(scale * self.fluctuations).all():
                invalid("scale_from", "a finite transferred prediction")
        if p.get("digest") != self._digest():
            invalid("path", "unchanged observations, fluctuations and calibration")

    def save(self, path):
        """Write the profile, scale provenance and model settings."""
        self._check_archive()
        super().save(path)


@dataclass(frozen=True)
class BFactorPrediction(_Profile):
    """Transferred estimates on a target with or without measured B factors."""

    atom_indices: np.ndarray
    fluctuations: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.b_factor_prediction@1"
    _units = {"fluctuations": "dimensionless"}
    _operation = "predict_b_factors"

    def _check_archive(self):
        super()._check_archive()
        if self.parameters["scale_source_digest"] is None:
            invalid("path", "a transferred scale with the original fit digest")

    def rows(self):
        """Yield original atom indices and predictions in square angstroms."""
        for atom, raw in zip(self.atom_indices, self.fluctuations, strict=True):
            yield dict(
                atom_index=int(atom),
                fluctuation=float(raw),
                predicted_angstrom2=float(raw * self.parameters["scale_angstrom2"]),
            )


@dataclass(frozen=True)
class BFactorComparison(_Profile):
    """Measured site B factors, unscaled fluctuations and their applied scale."""

    atom_indices: np.ndarray
    atom_counts: np.ndarray
    observed_angstrom2: np.ndarray
    fluctuations: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.b_factor_comparison@1"
    _units = {"observed_angstrom2": "angstrom**2", "fluctuations": "dimensionless"}

    _operation = "compare_b_factors"

    @property
    def correlation(self):
        """Return Pearson correlation or None for a constant local predictor."""
        x, y = self.observed_angstrom2, self.fluctuations
        if _constant(y):
            return None
        return _pearson(x / x.max(), y / y.max())

    @property
    def rmse(self):
        """Root mean square prediction error with the recorded scale."""
        errors = (
            self.parameters["scale_angstrom2"] * self.fluctuations
            - self.observed_angstrom2
        )
        maximum = np.max(np.abs(errors))
        rms = maximum * np.sqrt(np.mean((errors / maximum) ** 2)) if maximum else 0.0
        return puw.quantity(float(rms), "angstrom**2")

    def rows(self):
        """Yield the site observations and predictions in square angstroms."""
        for atom, count, obs, raw in zip(
            self.atom_indices,
            self.atom_counts,
            self.observed_angstrom2,
            self.fluctuations,
            strict=True,
        ):
            yield dict(
                atom_index=int(atom),
                atom_count=int(count),
                observed_angstrom2=float(obs),
                fluctuation=float(raw),
                predicted_angstrom2=float(raw * self.parameters["scale_angstrom2"]),
            )

    def _check_archive(self):
        super()._check_archive()
        atoms = self.atom_indices
        observation = self.parameters["observation"]
        if (
            self.atom_counts.shape != atoms.shape
            or self.atom_counts.dtype.kind not in "iu"
            or (self.atom_counts < 1).any()
            or (observation == "node" and (self.atom_counts != 1).any())
        ):
            invalid("path", "positive atom counts for the selected observable")
        if (
            self.observed_angstrom2.shape != atoms.shape
            or self.observed_angstrom2.dtype.kind != "f"
        ):
            invalid("path", "one observed B factor per selected node")
        local = self.predictor == "inverse_degree"
        validate_profile(self.observed_angstrom2, n_nodes=len(atoms), argument="path")
        validate_profile(
            self.fluctuations,
            n_nodes=len(atoms),
            argument="path",
            allow_positive_constant=local,
        )
        if self.parameters["scale_source_digest"] is None:
            scale = self.parameters["scale_angstrom2"]
            reference, _ = fit_profiles(
                self.observed_angstrom2,
                self.fluctuations,
                allow_constant_predictor=local,
            )
            if not np.isclose(scale, reference, rtol=1e-12, atol=0):
                invalid(
                    "path", "a least-squares scale consistent with the fitted sites"
                )


def _comparison(source, argument):
    if isinstance(source, (str, PathLike)):
        return BFactorComparison.load(source)
    if not isinstance(source, BFactorComparison):
        invalid(argument, "a BFactorComparison or its archive path")
    source._check_archive()
    return source


def _transfer(source, parameters):
    old = source.parameters
    if (
        any(parameters[key] != old[key] for key in ("n_modes", "observation"))
        or source.predictor != parameters.get("predictor", "spectral")
        or old["model"]["spring"]["kind"] == "callable"
    ):
        invalid(
            "scale_from",
            "the same predictor, observation, mode window and reproducible spring law",
        )
    _check_law(old["model"], parameters["model"], argument="scale_from")
    return old["scale_angstrom2"], old["scale_source_digest"] or old["digest"]


def _target(model, nodes, observation):
    if (
        type(model) not in (GaussianNetworkModel, AnisotropicNetworkModel)
        or model._network.periodic
    ):
        invalid("model", "an isolated GNM or ANM")
    if observation not in _OBSERVATIONS:
        invalid("observation", "node or group_heavy_mean")
    checked_node_order(model)
    return model._axis(nodes)


def _profile(model, axis, observation, n_modes, predictor, budget):
    solved = copy(model)
    if predictor == "spectral":
        solved.solve_modes("all", dense_memory_mib=budget)
        factors, _ = solved._spectral_factors(n_modes)
        block = factors.reshape(model.n_nodes, model._components, -1)
        raw = np.einsum("ijk,ijk->i", block, block)[axis]
    elif predictor == "inverse_degree":
        if n_modes != "all":
            invalid("n_modes", "'all' for a local predictor without a spectral window")
        degree = np.bincount(
            model._network.edges.ravel(),
            weights=np.repeat(model._weights, 2),
            minlength=model.n_nodes,
        )[axis]
        if (degree <= 0).any() or not np.isfinite(degree).all():
            invalid(
                "nodes", "finite positive total spring weight at every selected site"
            )
        raw = 1.0 / degree
    else:
        invalid("predictor", "spectral or inverse_degree")
    parameters = dict(
        model=solved._model_metadata(), observation=observation, n_modes=n_modes
    )
    if predictor == "inverse_degree":
        parameters["predictor"] = predictor
        meta = parameters["model"]
        meta.update(solver=None, spectrum="unused", n_zero_modes=None)
        for key in ("engine_requested", "assembly_engine"):
            meta.pop(key, None)
    return raw, parameters


def _finish(cls, model, parameters, **values):
    methods = [*model._citations(), f"molsysmt:{msm.__version__}"]
    if parameters.get("predictor") == "inverse_degree":
        methods.append("packing_background")
    result = cls(
        **values, parameters=parameters, attribution=record(cls._operation, methods)
    )
    parameters["digest"] = result._digest()
    result._check_archive()
    return result


@signal(tags=["enm", "b_factors"])
@arg_digest()
def compare_b_factors(
    model,
    nodes=None,
    *,
    observation="node",
    n_modes="all",
    scale_from=None,
    predictor="spectral",
    dense_memory_mib=256,
):
    """Fit a B-factor scale or evaluate a scale from another structure.

    Parameters
    ----------
    model : GaussianNetworkModel or AnisotropicNetworkModel
        Isolated central-spring network with measured atomic B factors.
    nodes : str, list of int or numpy.ndarray, optional
        Model positions in reporting order or an atom selection. All by default.
    observation : {'node', 'group_heavy_mean'}, default='node'
        Atomic B factor or mean over non-H, non-D atoms in each selected
        group. Group means require one selected node per group.
    n_modes : int or {'all'}, default='all'
        Lowest positive modes, including the entire last eigenvalue cluster.
    scale_from : BFactorComparison, str or ``os.PathLike``, optional
        Apply this calibration unchanged. Requires the same model family,
        cutoff, spring law, observation and requested mode window.
    predictor : {'spectral', 'inverse_degree'}, default='spectral'
        Site trace or reciprocal sum of incident spring weights. The
        latter is a local packing control and requires n_modes='all'.
        A constant local prediction has a defined RMSE and correlation None.
    dense_memory_mib : float, default=256
        Memory budget for the complete dense solve in MiB.

    Returns
    -------
    BFactorComparison
        Site traces with a common scale, Pearson correlation and RMSE.

    Notes
    -----
    The default fit minimizes squared error through the origin on the
    selected sites. The model and any existing GNM calibration are preserved.
    A transferred scale keeps the digest of its original fit. The caller
    controls the comparability of the site populations and partner states.

    Examples
    --------
    >>> from importlib.resources import files
    >>> import elastnetmt as enm
    >>> source = str(files("molsysmt").joinpath("data/pdb/1tcd.pdb"))
    >>> model = enm.GaussianNetworkModel(source, pbc=False)
    >>> fit = enm.compare_b_factors(model)
    >>> assert fit.atom_indices.size == model.n_nodes
    """
    with _without_tracking():
        axis = _target(model, nodes, observation)
        atoms = model.atom_indices[axis]
        observed, counts = _observations(model, atoms, observation)
        validate_profile(observed, n_nodes=len(axis), argument="b_factor")
        raw, parameters = _profile(
            model, axis, observation, n_modes, predictor, dense_memory_mib
        )
        local = predictor == "inverse_degree"
        if scale_from is None:
            scale, _ = fit_profiles(observed, raw, allow_constant_predictor=local)
            source = None
        else:
            validate_profile(
                raw,
                n_nodes=len(axis),
                argument="theoretical_b_factors",
                allow_positive_constant=local,
            )
            scale, source = _transfer(_comparison(scale_from, "scale_from"), parameters)
        parameters.update(scale_angstrom2=scale, scale_source_digest=source)
    return _finish(
        BFactorComparison,
        model,
        parameters,
        atom_indices=atoms,
        atom_counts=counts,
        observed_angstrom2=observed,
        fluctuations=raw,
    )


@signal(tags=["enm", "b_factors"])
@arg_digest()
def predict_b_factors(model, scale_from, nodes=None, *, dense_memory_mib=256):
    """Apply a calibration without reading target B factors.

    Parameters
    ----------
    model : GaussianNetworkModel or AnisotropicNetworkModel
        Isolated target with the same spring law and cutoff as the fit.
    scale_from : BFactorComparison, str or ``os.PathLike``
        Calibration supplying the observable, predictor, scale and window.
    nodes : str, list of int or numpy.ndarray, optional
        Target positions in reporting order. Defaults to every model node.
    dense_memory_mib : float, default=256
        Dense solve budget for spectral predictions in MiB.

    Returns
    -------
    BFactorPrediction
        Estimates with the original fit digest. A single site is allowed.
    """
    source = _comparison(scale_from, "scale_from")
    observation = source.parameters["observation"]
    with _without_tracking():
        axis = _target(model, nodes, observation)
        atoms = model.atom_indices[axis]
        if observation == "group_heavy_mean":
            groups = msm.get(
                model.molecular_system,
                element="atom",
                selection=np.sort(atoms),
                group_index=True,
            )
            if len(set(groups)) != len(atoms):
                invalid("nodes", "one target representative per group")
        raw, parameters = _profile(
            model,
            axis,
            observation,
            source.parameters["n_modes"],
            source.predictor,
            dense_memory_mib,
        )
        scale, digest = _transfer(source, parameters)
        parameters.update(scale_angstrom2=scale, scale_source_digest=digest)
    return _finish(
        BFactorPrediction, model, parameters, atom_indices=atoms, fluctuations=raw
    )


def _identities(result):
    labels = result.parameters["model"]["node_map"]
    positions = {atom: i for i, atom in enumerate(labels["atom_index"])}
    return {
        int(atom): tuple(
            (key, values[positions[atom]] if values is not None else None)
            for key, values in sorted(labels.items())
            if key != "atom_index"
        )
        for atom in result.atom_indices
    }


def _errors(result):
    errors = (
        result.parameters["scale_angstrom2"] * result.fluctuations
        - result.observed_angstrom2
    )
    # Scale first so a valid large profile can also be summarized.
    peak = float(np.max(np.abs(errors)))
    unit = errors / peak if peak else errors
    summary = dict(
        digest=result.parameters["digest"],
        scale_source_digest=result.parameters["scale_source_digest"],
        predictor=result.predictor,
        pearson=result.correlation,
        bias_angstrom2=peak * float(np.mean(unit)),
        mae_angstrom2=peak * float(np.mean(np.abs(unit))),
        rmse_angstrom2=float(puw.get_value(result.rmse, to_unit="angstrom**2")),
    )
    return errors, summary


@signal(tags=["enm", "b_factors"])
@arg_digest()
def compare_b_factor_errors(reference, variant):
    """Pair prediction errors on identical measured sites without refitting.

    Parameters
    ----------
    reference, variant : BFactorComparison, str or ``os.PathLike``
        Checked results from the same structure, atom identities and
        experimental observable. Model settings and site order may differ.

    Returns
    -------
    dict
        Bias (predicted minus observed), MAE, RMSE, Pearson and paired
        errors in reference order. A negative RMSE change favors the
        variant. Count absolute errors tied to 1e-12 relative or 1e-12 Å²
        absolute tolerance separately. A null scale source denotes a fit
        to the reported sites.
    """
    first, second = _comparison(reference, "reference"), _comparison(variant, "variant")
    if (
        first.structure_index != second.structure_index
        or first.parameters["observation"] != second.parameters["observation"]
        or _identities(first) != _identities(second)
    ):
        invalid(
            "variant", "the same structure, atom identities and B-factor observable"
        )
    mapped = {a: i for i, a in enumerate(second.atom_indices)}
    order = [mapped[a] for a in first.atom_indices]
    if not np.array_equal(
        first.atom_counts, second.atom_counts[order]
    ) or not np.allclose(
        first.observed_angstrom2,
        second.observed_angstrom2[order],
        rtol=1e-12,
        atol=1e-12,
    ):
        invalid("variant", "matching observations and contributing atom counts")
    a, base = _errors(first)
    b, other = _errors(second)
    b = b[order]
    tied = np.isclose(np.abs(a), np.abs(b), rtol=1e-12, atol=1e-12)
    better = (np.abs(b) < np.abs(a)) & ~tied
    return dict(
        structure_index=first.structure_index,
        observation=first.parameters["observation"],
        reference=base,
        variant=other,
        delta_rmse_angstrom2=other["rmse_angstrom2"] - base["rmse_angstrom2"],
        sites=len(order),
        improved=int(better.sum()),
        tied=int(tied.sum()),
        worsened=int((~better & ~tied).sum()),
        atom_indices=first.atom_indices.tolist(),
        reference_errors_angstrom2=a.tolist(),
        variant_errors_angstrom2=b.tolist(),
    )
