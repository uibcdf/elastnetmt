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


@dataclass(frozen=True)
class BFactorComparison(NumericResultArchive):
    """Measured site B factors, unscaled fluctuations and their applied scale."""

    atom_indices: np.ndarray
    atom_counts: np.ndarray
    observed_angstrom2: np.ndarray
    fluctuations: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.b_factor_comparison@1"
    _units = {"observed_angstrom2": "angstrom**2", "fluctuations": "dimensionless"}

    @property
    def structure_index(self):
        """Structure used for the model and the observations."""
        return self.parameters["model"]["source_frame"]

    @property
    def scale(self):
        """Applied scale in square angstroms per unit fluctuation."""
        return puw.quantity(self.parameters["scale_angstrom2"], "angstrom**2")

    @property
    def predicted(self):
        """Predicted B factors as a square-length quantity."""
        return self.scale * self.fluctuations

    @property
    def correlation(self):
        """Pearson correlation of observed values and the unscaled site traces."""
        x, y = self.observed_angstrom2, self.fluctuations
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
            or observation not in _OBSERVATIONS
            or (n_modes != "all" and (type(n_modes) is not int or n_modes < 1))
            or self.attribution.get("operation") != "compare_b_factors"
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
            or self.atom_counts.shape != atoms.shape
            or self.atom_counts.dtype.kind not in "iu"
            or (self.atom_counts < 1).any()
            or (observation == "node" and (self.atom_counts != 1).any())
        ):
            invalid(
                "path",
                "an isolated model, site counts and a positive B-factor calibration",
            )
        for profile in (self.observed_angstrom2, self.fluctuations):
            if profile.shape != atoms.shape or profile.dtype.kind != "f":
                invalid("path", "one B factor and fluctuation per selected node")
            validate_profile(profile, n_nodes=len(atoms), argument="path")
        with np.errstate(over="ignore"):
            if not np.isfinite(scale * self.fluctuations).all():
                invalid("scale_from", "a finite transferred prediction")
        if p.get("digest") != self._digest():
            invalid("path", "unchanged observations, fluctuations and calibration")
        if source is None:
            reference, _ = fit_profiles(self.observed_angstrom2, self.fluctuations)
            if not np.isclose(scale, reference, rtol=1e-12, atol=0):
                invalid(
                    "path", "a least-squares scale consistent with the fitted sites"
                )

    def save(self, path):
        """Write the measured profile, scale provenance and model settings."""
        self._check_archive()
        super().save(path)


def _transfer(source, parameters):
    if isinstance(source, (str, PathLike)):
        source = BFactorComparison.load(source)
    if not isinstance(source, BFactorComparison):
        invalid("scale_from", "a BFactorComparison or its archive path")
    source._check_archive()
    old = source.parameters
    if (
        any(parameters[key] != old[key] for key in ("n_modes", "observation"))
        or old["model"]["spring"]["kind"] == "callable"
    ):
        invalid(
            "scale_from",
            "the same observation, mode window and reproducible spring law",
        )
    _check_law(old["model"], parameters["model"], argument="scale_from")
    return old["scale_angstrom2"], old["scale_source_digest"] or old["digest"]


@signal(tags=["enm", "b_factors"])
@arg_digest()
def compare_b_factors(
    model,
    nodes=None,
    *,
    observation="node",
    n_modes="all",
    scale_from=None,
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
    if (
        type(model) not in (GaussianNetworkModel, AnisotropicNetworkModel)
        or model._network.periodic
    ):
        invalid("model", "an isolated GNM or ANM")
    if observation not in _OBSERVATIONS:
        invalid("observation", "node or group_heavy_mean")
    axis = model._axis(nodes)
    atoms = model.atom_indices[axis]
    with _without_tracking():
        checked_node_order(model)
        observed, counts = _observations(model, atoms, observation)
        validate_profile(observed, n_nodes=len(axis), argument="b_factor")
        solved = copy(model)
        solved.solve_modes("all", dense_memory_mib=dense_memory_mib)
        factors, _ = solved._spectral_factors(n_modes)
        block = factors.reshape(model.n_nodes, model._components, -1)
        raw = np.einsum("ijk,ijk->i", block, block)[axis]
        parameters = dict(
            model=solved._model_metadata(), observation=observation, n_modes=n_modes
        )
        if scale_from is None:
            scale, _ = fit_profiles(observed, raw)
            source = None
        else:
            validate_profile(raw, n_nodes=len(axis), argument="theoretical_b_factors")
            scale, source = _transfer(scale_from, parameters)
        parameters.update(scale_angstrom2=scale, scale_source_digest=source)
    result = BFactorComparison(
        atoms,
        counts,
        observed,
        raw,
        parameters,
        record(
            "compare_b_factors", [*solved._citations(), f"molsysmt:{msm.__version__}"]
        ),
    )
    parameters["digest"] = result._digest()
    result._check_archive()
    return result
