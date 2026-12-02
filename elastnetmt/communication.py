"""Communication observables on weighted Gaussian network models."""

from dataclasses import dataclass

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import QuantityArgumentError, invalid
from ._private.network_analysis import coordinate_digest, write_result_archive
from ._private.smonitor import InvalidSpectrumError
from ._pyunitwizard import puw
from .model import GaussianNetworkModel


@dataclass(frozen=True)
class PassageTimes:
    """Expected steps on a source-by-receiver axis of original atom indices."""

    first_passage: np.ndarray
    commute: np.ndarray
    source_atoms: np.ndarray
    receiver_atoms: np.ndarray
    source_components: np.ndarray
    receiver_components: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.passage_times@1"
    _arrays = (
        "first_passage",
        "commute",
        "source_atoms",
        "receiver_atoms",
        "source_components",
        "receiver_components",
    )
    _units = {"first_passage": "steps", "commute": "steps"}

    @property
    def unreachable(self):
        """True for source–receiver pairs in distinct connected components."""
        return self.source_components[:, None] != self.receiver_components

    def save(self, path):
        """Write the selected step counts, axes and graph provenance."""
        write_result_archive(
            path,
            {
                "schema": self._schema,
                "units": self._units,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in self._arrays},
        )

    @classmethod
    def load(cls, path):
        """Reopen the selected queries and validate their graph semantics."""
        arrays, metadata = read_numeric_archive(path, cls._schema, cls._arrays)
        if metadata.get("units") != cls._units or not all(
            isinstance(metadata.get(key), dict) for key in ("attribution", "parameters")
        ):
            invalid("path", "step units, parameters and provenance for passage times")
        for name in ("source", "receiver"):
            atoms = atom_axis(arrays[f"{name}_atoms"], np.iinfo(np.int64).max)
            components = arrays[f"{name}_components"]
            if (
                components.shape != atoms.shape
                or components.dtype.kind not in "iu"
                or (components < 0).any()
            ):
                invalid("path", "nonnegative component labels on both saved atom axes")
        result = cls(
            **arrays,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )
        self_pairs = result.source_atoms[:, None] == result.receiver_atoms
        inaccessible = result.unreachable
        if np.any(self_pairs & inaccessible):
            invalid("path", "consistent component labels for shared nodes")
        for values, minimum in ((result.first_passage, 1), (result.commute, 2)):
            if (
                values.shape != inaccessible.shape
                or values.dtype.kind not in "iuf"
                or not np.array_equal(np.isposinf(values), inaccessible)
                or not np.isfinite(values[~inaccessible]).all()
                or np.any(values[self_pairs] != 0)
                or np.any(values[~(self_pairs | inaccessible)] < minimum)
            ):
                invalid(
                    "path", "valid step counts on the saved source and receiver axes"
                )
        if np.any(result.commute[~inaccessible] < result.first_passage[~inaccessible]):
            invalid("path", "commute times including the forward passage")
        return result


@signal(tags=["enm", "gnm", "communication"])
@arg_digest()
def passage_times(model, sources=None, receivers=None):
    """Compute first-passage and commute times on the complete GNM graph.

    Sources and receivers take node positions or MolSysMT selections. A
    transition chooses a neighbor with probability proportional to its spring
    weight. A return trip adds the expected steps in each direction. Self
    passage takes zero steps and disconnected pairs take infinitely many.
    The sparse grounded solve does not require normal modes.
    """
    from . import _rust

    if not isinstance(model, GaussianNetworkModel):
        invalid("model", "a GaussianNetworkModel with nonnegative springs")
    source = model._axis(sources, "sources")
    receiver = model._axis(receivers, "receivers")
    try:
        hit, commute, components = _rust.passage_times(
            model.n_nodes, model._network.edges, model._weights, source, receiver
        )
    except ValueError as error:
        raise InvalidSpectrumError(
            extra={"model": "GNM first-passage", "reason": str(error)}
        ) from error
    cutoff = model._network.cutoff

    return PassageTimes(
        hit,
        commute,
        model.atom_indices[source],
        model.atom_indices[receiver],
        components[source],
        components[receiver],
        {
            "structure_index": model._input_structure_index,
            "source_atoms": model.atom_indices.tolist(),
            "node_map": model._portable_node_map(),
            "coordinate_digest_nm": coordinate_digest(model._coordinates()),
            "boundary": "periodic" if model._network.periodic else "isolated",
            "cutoff": {"kind": "all_pairs"}
            if isinstance(cutoff, str)
            else {"value": float(puw.get_value(cutoff, to_unit="nm")), "unit": "nm"},
            "spring": model.spring_parameters,
            "solver": "Faer sparse grounded Cholesky",
        },
        model._credit("passage_times", "GNM_passage_times"),
    )


@dataclass(frozen=True)
class EntropyTransfer:
    """Gaussian transfer entropy for ordered atom pairs at declared lags."""

    atom_pairs: np.ndarray
    lags: np.ndarray
    forward: np.ndarray
    reverse: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.entropy_transfer@1"
    _arrays = ("atom_pairs", "lags", "forward", "reverse")

    @property
    def net(self):
        """Directed transfer minus transfer in the reverse direction, in nats."""
        return self.forward - self.reverse

    @property
    def integrated_net(self):
        """Trapezoidal integral in nats times the recorded lag unit."""
        if self.lags.size < 2:
            return np.full(len(self.atom_pairs), np.nan)
        net = self.net
        return np.sum((net[:, 1:] + net[:, :-1]) * np.diff(self.lags) / 2, axis=1)

    def save(self, path):
        """Persist directed values so the net curve and integral can be recovered."""
        write_result_archive(
            path,
            {
                "schema": self._schema,
                "value_unit": "nat",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in self._arrays},
        )

    @classmethod
    def load(cls, path):
        """Restore the same lag grid, units and undefined values."""
        arrays, meta = read_numeric_archive(path, cls._schema, cls._arrays)
        params, attribution = meta.get("parameters"), meta.get("attribution")
        pairs, lags = arrays["atom_pairs"], arrays["lags"]
        if (
            meta.get("value_unit") != "nat"
            or not isinstance(params, dict)
            or params.get("lag_unit") not in ("reduced", "ps")
            or not isinstance(attribution, dict)
            or pairs.ndim != 2
            or pairs.shape[1] != 2
            or not len(pairs)
            or pairs.dtype.kind not in "iu"
            or np.any(pairs < 0)
            or not _valid_lags(lags)
        ):
            invalid("path", "ordered atom pairs and a declared, increasing lag grid")
        for values in (arrays["forward"], arrays["reverse"]):
            if (
                values.shape != (len(pairs), len(lags))
                or values.dtype.kind != "f"
                or np.isinf(values).any()
                or np.any(values < 0)
            ):
                invalid("path", "nonnegative directed entropy transfer in nats")
        return cls(**arrays, parameters=params, attribution=attribution)


def _valid_lags(values):
    return (
        values.ndim == 1
        and values.size > 0
        and values.dtype.kind in "iuf"
        and np.isfinite(values).all()
        and values[0] >= 0
        and np.all(values[1:] > values[:-1])
    )


@signal(tags=["enm", "gnm", "communication"])
@arg_digest()
def entropy_transfer(model, pairs, lags, *, n_modes="all", relaxation_time=None):
    """Compute transfer entropy for GNM node pairs using overdamped correlations.

    Supply increasing nonnegative lags as reduced time. With a calibrated
    relaxation_time, supply lags as a quantity in time units. The time
    constant sets the decay law exp(-eigenvalue * lag / relaxation_time).
    Singular conditional distributions give NaN. Identical nonzero-variance
    nodes have zero transfer to themselves.
    """
    from . import _rust

    if not isinstance(model, GaussianNetworkModel):
        invalid("model", "a GaussianNetworkModel")
    pairs = np.asarray(pairs)
    if (
        pairs.ndim != 2
        or pairs.shape[1] != 2
        or not len(pairs)
        or pairs.dtype.kind not in "iu"
        or (pairs < 0).any()
        or (pairs >= model.n_nodes).any()
    ):
        invalid("pairs", "a nonempty array of (source, receiver) node positions")
    if relaxation_time is None:
        lag_unit = "reduced"
        lag_values = np.atleast_1d(lags)
        time_constant = 1.0
    else:
        lag_unit = "ps"
        try:
            lag_values = np.atleast_1d(
                puw.get_value(
                    puw.ensure_quantity(lags, standardized=False), to_unit=lag_unit
                )
            )
            time_constant = float(
                puw.get_value(
                    puw.ensure_quantity(relaxation_time, standardized=False),
                    to_unit=lag_unit,
                )
            )
        except (QuantityArgumentError, TypeError, ValueError):
            invalid(
                "lags/relaxation_time",
                "lags and a positive relaxation time in time units",
            )
    if (
        not _valid_lags(lag_values)
        or not np.isfinite(time_constant)
        or time_constant <= 0
    ):
        invalid(
            "lags/relaxation_time",
            "nonnegative increasing lags and a positive relaxation time",
        )
    lag_values = lag_values.astype(float)
    with np.errstate(over="ignore"):
        reduced_lags = lag_values / time_constant
    if not np.isfinite(reduced_lags).all():
        invalid("lags", "lags within the numerical range of the relaxation law")
    factors, total = model._spectral_factors(n_modes)
    count = factors.shape[1]
    eigenvalues = model._eigenvalues[model._eigenvalues > 0][:count]
    forward, reverse = _rust.entropy_transfer(
        factors, eigenvalues, pairs.astype(np.int64, copy=False), reduced_lags
    )
    parameters = {
        "model": model._model_metadata(),
        "lag_unit": lag_unit,
        "n_modes": count,
        "total_modes": total,
        "relaxation_time": None
        if relaxation_time is None
        else {"value": time_constant, "unit": "ps"},
        "lag_rule": "overdamped GNM",
        "integration": "trapezoidal integral of forward minus reverse",
    }
    return EntropyTransfer(
        model.atom_indices[pairs],
        lag_values,
        forward,
        reverse,
        parameters,
        model._credit("entropy_transfer", "GNM_entropy_transfer"),
    )
