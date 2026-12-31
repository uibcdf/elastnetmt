"""Compare mapped mutation cycles across preparations and network settings."""

from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass
from os import PathLike

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import numeric_digest, read_numeric_archive
from ._private.arguments import digest_zero_tolerance, invalid
from ._private.contact_graph import atom_correspondence
from ._private.network_analysis import write_result_archive
from .contact_changes import _UNITS
from .mutation_cycle_decomposition import (
    _STATUSES,
    _TERMS,
    MutationCycleDecomposition,
    _PairContributions,
)
from .partner_effects import _match_axis
from .partner_mutation_cycle import _CONTEXTS, _STATES, PartnerMutationCycle, _cycle
from .robustness import _axis_index, _number
from .springs import scalar

_UNIT = _UNITS["relative_fluctuations"]
_PREDICTIONS = ("spring_prediction", "operator_prediction")
_COLUMNS = (*_STATES, *_PREDICTIONS)
_OPERATION = "summarize_mutation_cycle_robustness"


def _pair_indices(atoms, pairs):
    """Convert caller-ordered original atom pairs to positions without sorting them."""
    index = _axis_index(atoms, "reference_atoms")
    if pairs is None:
        return np.triu_indices(len(index), 1)
    try:
        values = (
            pairs if isinstance(pairs, np.ndarray) else np.asarray(pairs, dtype=object)
        )
    except (TypeError, ValueError):
        invalid("pairs", "a sequence of original atom pairs")
    if values.ndim != 2 or not len(values) or values.shape[1] != 2:
        invalid("pairs", "a nonempty sequence of original atom pairs")
    if values.dtype.kind == "O":
        if any(
            isinstance(i, bool)
            or not isinstance(i, (int, np.integer))
            or i not in index
            for i in values.flat
        ):
            invalid("pairs", "integer indices on the reference reporter axis")
        values = values.astype(np.int64)
    if values.dtype.kind not in "iu" or not np.isin(values, atoms).all():
        invalid("pairs", "original atom indices on the reference reporter axis")
    order = np.argsort(atoms)
    i, j = order[np.searchsorted(atoms[order], values)].T
    keys = np.minimum(i, j) * len(index) + np.maximum(i, j)
    if (i == j).any() or len(np.unique(keys)) != len(values):
        invalid("pairs", "distinct unordered pairs of different reporters")
    return i, j


@dataclass(frozen=True)
class CycleMeasurements(_PairContributions):
    """Fluctuations for one context, organized by configuration and pair.

    The ``measurements`` mapping contains the four native responses keyed
    by reference, single_a, single_b and double. The arrays
    ``spring_prediction`` and ``operator_prediction`` give the two predicted
    double responses. Each array has one row per configuration and one
    column per requested pair. A gap is NaN.
    """

    measurements: dict
    spring_prediction: np.ndarray
    operator_prediction: np.ndarray

    def _columns(self):
        return {
            **self.measurements,
            "spring_prediction": self.spring_prediction,
            "operator_prediction": self.operator_prediction,
        }


@dataclass(frozen=True)
class CycleStatistics:
    """Signed summaries of one observable on a specified set of configurations.

    Columns follow ``pairs``. Rows of ``values`` follow ``configurations``.
    Missing values are NaN. Counts use the absolute zero tolerance.
    Minimum, median and maximum retain the original scale and precision.
    """

    term: str
    context: str
    support: str
    configurations: tuple[str, ...]
    pairs: np.ndarray
    zero_tolerance: float
    values: np.ndarray
    minimum: np.ndarray
    median: np.ndarray
    maximum: np.ndarray
    positive: np.ndarray
    negative: np.ndarray
    zero: np.ndarray

    @property
    def observed(self):
        """Number of finite values per pair after restricting support."""
        return self.positive + self.negative + self.zero

    @property
    def changes_sign(self):
        """True where both positive and negative observations occur, in any order."""
        return (self.positive > 0) & (self.negative > 0)

    @property
    def has_zero_and_nonzero(self):
        """True where a value inside the zero tolerance and one outside coexist."""
        return (self.zero > 0) & ((self.positive + self.negative) > 0)

    def rows(self):
        """Yield signed ranges and individual values with missing entries as None."""
        count = self.observed
        changes = self.changes_sign
        mixed = self.has_zero_and_nonzero
        for j, pair in enumerate(self.pairs):
            yield dict(
                pair=tuple(pair.tolist()),
                observed=int(count[j]),
                missing=len(self.configurations) - int(count[j]),
                minimum=_number(self.minimum[j], float),
                median=_number(self.median[j], float),
                maximum=_number(self.maximum[j], float),
                positive=int(self.positive[j]),
                negative=int(self.negative[j]),
                zero=int(self.zero[j]),
                changes_sign=bool(changes[j]) if count[j] >= 2 else None,
                has_zero_and_nonzero=bool(mixed[j]) if count[j] >= 2 else None,
                values={
                    name: _number(v, float)
                    for name, v in zip(
                        self.configurations, self.values[:, j], strict=True
                    )
                },
            )


def _labels(values, allowed):
    if (
        not isinstance(values, (list, tuple))
        or not values
        or any(
            not isinstance(name, str) or not name.strip() or name not in allowed
            for name in values
        )
        or len(set(values)) != len(values)
    ):
        invalid(
            "configurations", "distinct, nonempty configuration labels from the study"
        )
    return tuple(values)


@dataclass(frozen=True)
class MutationCycleRobustness:
    """Mapped pair measurements across a named set of model configurations.

    ``mapped_atoms`` gives original atom indices for each preparation in
    configuration and reference reporter order. A gap is -1. Each panel,
    ``without_partner`` or ``with_partner``, has four ``measurements`` and
    two predictions in configuration and pair order. The ``inputs`` mapping
    retains graph identities, model settings and both prediction statuses.
    ``input_attribution`` preserves the credits of each source calculation.
    """

    configurations: tuple[str, ...]
    reference_configuration: str
    reference_atoms: np.ndarray
    mapped_atoms: dict
    pairs: np.ndarray
    without_partner: CycleMeasurements
    with_partner: CycleMeasurements
    zero_tolerance: float
    inputs: dict
    input_attribution: dict
    attribution: dict

    _schema = "elastnetmt.mutation_cycle_robustness@1"

    @property
    def unavailable_configurations(self):
        """Labels for which no cycle was supplied."""
        return tuple(
            label for label in self.configurations if self.inputs[label] is None
        )

    @property
    def effect_cycle(self):
        """Cycle in the partner effect, retaining the original subtraction order."""
        return _cycle(
            {
                key: self.with_partner.measurements[key]
                - self.without_partner.measurements[key]
                for key in _STATES
            }
        )

    def statistics(
        self,
        term="observed_cycle",
        *,
        context="effect",
        support="available",
        configurations=None,
    ):
        """Summarize one term with optional paired restrictions.

        Select ``observed_cycle``, ``spring_prediction``, ``operator_prediction``,
        ``raw_contribution``, ``relaxation_contribution``,
        ``stiffness_contribution`` or ``inversion_contribution``.
        Use ``without_partner``, ``with_partner`` or ``effect`` (with minus
        without). The default uses all available values of this term.
        With ``support="stiffness"``, require both effective predictions.
        With ``support="complete"``, also require both spring predictions.
        These masks apply even when inspecting just one context.
        Pass a list or tuple of configuration labels to examine a subset.
        """
        if not isinstance(term, str) or term not in (
            "observed_cycle",
            *_PREDICTIONS,
            *_TERMS,
        ):
            invalid("term", "a cycle, prediction or signed contribution")
        if not isinstance(context, str) or context not in (*_CONTEXTS, "effect"):
            invalid("context", "without_partner, with_partner or effect")
        if not isinstance(support, str) or support not in (
            "available",
            "stiffness",
            "complete",
        ):
            invalid("support", "available, stiffness or complete")
        positions = {name: i for i, name in enumerate(self.configurations)}
        names = (
            self.configurations
            if configurations is None
            else _labels(configurations, positions)
        )
        rows = [positions[name] for name in names]
        if context != "effect":
            values = getattr(getattr(self, context), term)[rows]
        elif term == "observed_cycle":
            values = self.effect_cycle[rows]
        else:
            values = (
                getattr(self.with_partner, term)[rows]
                - getattr(self.without_partner, term)[rows]
            )
        if support != "available":
            for panel in (self.without_partner, self.with_partner):
                values[~np.isfinite(panel.operator_prediction[rows])] = np.nan
                if support == "complete":
                    values[~np.isfinite(panel.spring_prediction[rows])] = np.nan
        # Handle fully unsupported pairs explicitly to avoid empty-slice warnings.
        used = np.isfinite(values).any(axis=0)
        ranges = np.full((3, len(self.pairs)), np.nan)
        if np.any(used):
            available = values[:, used]
            for row, reduce in zip(
                ranges, (np.nanmin, np.nanmedian, np.nanmax), strict=True
            ):
                row[used] = reduce(available, axis=0)
        tol = self.zero_tolerance
        return CycleStatistics(
            term,
            context,
            support,
            names,
            self.pairs,
            tol,
            values,
            *ranges,
            positive=(values > tol).sum(axis=0),
            negative=(values < -tol).sum(axis=0),
            zero=(np.abs(values) <= tol).sum(axis=0),
        )

    def rows(self):
        """Yield observed partner-effect statistics for every requested pair."""
        return self.statistics().rows()

    def save(self, path):
        """Save pair measurements, predictions, correspondence and provenance to NPZ."""
        _validate(self)
        arrays = dict(
            reference_atoms=self.reference_atoms, pairs=self.pairs, **self.mapped_atoms
        )
        for context in _CONTEXTS:
            for name, values in getattr(self, context)._columns().items():
                arrays[f"{context}_{name}"] = values
        metadata = dict(
            schema=self._schema,
            unit=_UNIT,
            configurations=self.configurations,
            reference_configuration=self.reference_configuration,
            zero_tolerance=self.zero_tolerance,
            inputs=self.inputs,
            input_attribution=self.input_attribution,
            attribution=self.attribution,
        )
        metadata["digest"] = numeric_digest(metadata, arrays)
        write_result_archive(path, metadata, **arrays)

    @classmethod
    def load(cls, path):
        """Restore the summary without the input files, new solves or new credits."""
        keys = ["reference_atoms", "pairs", *_STATES]
        keys.extend(f"{context}_{key}" for context in _CONTEXTS for key in _COLUMNS)
        arrays, meta = read_numeric_archive(path, cls._schema, keys)
        checksum = meta.pop("digest", None)
        if meta.get("unit") != _UNIT or checksum != numeric_digest(meta, arrays):
            invalid("path", "unchanged cycle measurements, units, axes and provenance")
        panels = {}
        for context in _CONTEXTS:
            columns = {key: arrays[f"{context}_{key}"] for key in _COLUMNS}
            panels[context] = CycleMeasurements(
                {name: columns.pop(name) for name in _STATES}, **columns
            )
        result = cls(
            configurations=tuple(meta["configurations"]),
            reference_configuration=meta["reference_configuration"],
            reference_atoms=arrays["reference_atoms"],
            pairs=arrays["pairs"],
            mapped_atoms={name: arrays[name] for name in _STATES},
            **panels,
            zero_tolerance=meta["zero_tolerance"],
            inputs=meta["inputs"],
            input_attribution=meta["input_attribution"],
            attribution=meta["attribution"],
        )
        _validate(result)
        return result


def _validate(result):
    """Check each numeric column against the maps and saved prediction statuses."""
    digest_zero_tolerance(result.zero_tolerance)
    labels = _labels(result.configurations, result.inputs)
    shape = (len(labels), len(result.reference_atoms))
    available = [label for label in labels if result.inputs[label] is not None]
    if (
        not available
        or result.reference_configuration != available[0]
        or set(result.inputs) != set(labels)
        or set(result.input_attribution) != set(available)
        or result.attribution.get("operation") != _OPERATION
    ):
        invalid("path", "the recorded configurations, tolerance and source credits")
    i, j = _pair_indices(result.reference_atoms, result.pairs)
    observed = {}
    for name in _STATES:
        axis = result.mapped_atoms[name]
        if axis.shape != shape or axis.dtype.kind != "i" or np.any(axis < -1):
            invalid("path", "original integer atom indices and -1 for gaps")
        for row in axis:
            if len(np.unique(row[row >= 0])) != (row >= 0).sum():
                invalid("path", "one-to-one correspondence on each reporter axis")
        if name != "reference" and np.any(
            (axis >= 0) & (result.mapped_atoms["reference"] < 0)
        ):
            invalid("path", "each mapped variant atom paired with a reference atom")
        observed[name] = (axis[:, i] >= 0) & (axis[:, j] >= 0)
    if not np.array_equal(
        result.mapped_atoms["reference"][labels.index(available[0])],
        result.reference_atoms,
    ):
        invalid("path", "a common reference reporter order")
    complete = np.logical_and.reduce(list(observed.values()))
    for context in _CONTEXTS:
        statuses = {key: [] for key in _PREDICTIONS}
        for k, label in enumerate(labels):
            info = result.inputs[label]
            if info is None and np.any(result.mapped_atoms["reference"][k] >= 0):
                invalid("path", "no atom matches for a missing configuration")
            for key in _PREDICTIONS:
                status = (
                    "not_supplied"
                    if info is None
                    else info[context][key.replace("prediction", "status")]
                )
                allowed = (*_STATUSES, "not_supplied")
                if key == "spring_prediction":
                    allowed += ("negative_spring", "incomplete_map")
                if status not in allowed:
                    invalid("path", "known prediction statuses")
                statuses[key].append(status == "available")
        expected = {
            **observed,
            **{
                key: complete & np.asarray(values)[:, None]
                for key, values in statuses.items()
            },
        }
        for name, values in getattr(result, context)._columns().items():
            mask = expected[name]
            if (
                values.shape != mask.shape
                or values.dtype.kind != "f"
                or not np.isfinite(values[mask]).all()
                or np.any(values[mask] < 0)
                or not np.isnan(values[~mask]).all()
            ):
                invalid("path", f"{context} {name} values on the recorded support")


def _read(value, label):
    from .archives import load_result

    archived = isinstance(value, (str, PathLike))
    if archived:
        value = load_result(value)
    parts = value if isinstance(value, MutationCycleDecomposition) else None
    cycle = value if parts is None else parts.cycle
    if not isinstance(cycle, PartnerMutationCycle):
        invalid("cycles", f"a cycle, decomposition, archive or None for {label!r}")
    # The archive reader already checked all measurements and axes.
    if not archived:
        value._archive_data()
    return cycle, parts


def _settings(cycle, parts):
    source = cycle.single_a.with_partner.reference_metadata
    info = {key: deepcopy(source[key]) for key in ("type", "spring", "cutoff")}
    info["n_modes"] = cycle.single_a.with_partner.n_modes
    info["alignment_atoms"] = deepcopy(source.get("alignment_atoms"))
    for context in _CONTEXTS:
        panel = getattr(parts, context) if parts is not None else None
        graphs = {}
        for state in _STATES:
            pair = cycle.single_a if state == "reference" else getattr(cycle, state)
            role = "reference" if state == "reference" else "variant"
            metadata = getattr(getattr(pair, context), role + "_metadata")
            graphs[state] = {
                key: metadata[key]
                for key in ("coordinate_digest_nm", "graph_digest", "spectrum")
            }
        info[context] = dict(
            spring_status=panel.spring_status if panel is not None else "not_supplied",
            operator_status=panel.operator_status
            if panel is not None
            else "not_supplied",
            graphs=graphs,
        )
    return info


@signal(tags=["enm", "partner", "mutation", "robustness"])
@arg_digest()
def summarize_mutation_cycle_robustness(
    cycles,
    *,
    atom_maps=None,
    pairs=None,
    zero_tolerance=1e-12,
    dense_memory_mib=256,
    skip_digestion=False,
):
    """Compare the same reporter pairs across a labeled grid of mutation cycles.

    Parameters
    ----------
    cycles : dict
        Nonempty string labels mapped to a ``PartnerMutationCycle``, a
        ``MutationCycleDecomposition``, an NPZ path to either result, or
        None for an unavailable configuration. Use one model family and
        comparable spring scales. Supply at least one result. Predictions
        are used only when a decomposition is supplied.
    atom_maps : dict, optional
        From each other configuration label to a partial one-to-one map
        of original reference reporter atom indices. The first available
        configuration defines the common axis. Omit a label or use None
        only for identical atom indexing and matching reporter sets.
    pairs : list or numpy.ndarray, optional
        Distinct pairs of original reporter atom indices in the first
        available configuration. Defaults to all unordered pairs.
    zero_tolerance : float, default=1e-12
        Absolute threshold for counting zeros in inverse model spring units.
        Does not round the observations, medians or extrema.
    dense_memory_mib : float, default=256
        Estimated dense pair storage budget, excluding input results.
    skip_digestion : bool, default=False
        Reserved for internal calls.

    Returns
    -------
    MutationCycleRobustness
        Pair identities, eight measurements and available predictions
        for each setting. Use ``statistics()`` to restrict support.

    Notes
    -----
    The operation does not solve models or infer chemical correspondence.
    The caller checks that both substitutions and the partner play the
    same roles in each configuration. A range over model choices describes
    sensitivity to those choices. It is not a statistical confidence interval.
    """
    if not isinstance(cycles, Mapping) or not cycles:
        invalid("cycles", "a nonempty mapping of configuration labels to results")
    labels = _labels(tuple(cycles), cycles)
    available = [key for key in labels if cycles[key] is not None]
    if not available:
        invalid("cycles", "at least one available result")
    maps = {} if atom_maps is None else atom_maps
    if not isinstance(maps, Mapping) or not set(maps) <= set(available[1:]):
        invalid("atom_maps", "maps for available configurations after the reference")
    budget = scalar(dense_memory_mib, "dense_memory_mib")
    first_label = available[0]
    first = _read(cycles[first_label], first_label)
    atoms = first[0].reference_atoms.copy()
    n = len(atoms)
    selected_pairs = None if pairs is None else _pair_indices(atoms, pairs)
    count = n * (n - 1) // 2 if selected_pairs is None else len(selected_pairs[0])
    if 8 * ((24 * len(labels) + 10) * count + 4 * len(labels) * n) > budget * 2**20:
        invalid(
            "dense_memory_mib", "a budget covering the requested pairs and settings"
        )
    i, j = _pair_indices(atoms, None) if selected_pairs is None else selected_pairs
    mapped = {name: np.full((len(labels), n), -1, dtype=np.int64) for name in _STATES}
    panels = {}
    for context in _CONTEXTS:
        columns = {key: np.full((len(labels), count), np.nan) for key in _COLUMNS}
        panels[context] = CycleMeasurements(
            {key: columns.pop(key) for key in _STATES}, **columns
        )
    inputs = dict.fromkeys(labels)
    credits = {}
    for k, label in enumerate(labels):
        if cycles[label] is None:
            continue
        cycle, parts = first if label == first_label else _read(cycles[label], label)
        info = _settings(cycle, parts)
        inputs[label] = info
        if info["type"] != inputs[first_label]["type"]:
            invalid("cycles", "one model family across configurations")
        credits[label] = dict(cycle=deepcopy(cycle.attribution))
        if parts is not None:
            credits[label]["decomposition"] = deepcopy(parts.attribution)
        mapping = atom_correspondence(atoms, cycle.reference_atoms, maps.get(label))
        index = _match_axis(atoms, cycle.reference_atoms, mapping)
        present = index >= 0
        for state in _STATES:
            native = (
                cycle.reference_atoms
                if state == "reference"
                else getattr(cycle, state).variant_atoms
            )
            mapped[state][k, present] = native[index[present]]
        valid = present[i] & present[j]
        selected = (index[i[valid]], index[j[valid]])
        for context, panel in panels.items():
            for name, values in getattr(cycle, context).items():
                panel.measurements[name][k, valid] = values[selected]
            if parts is not None:
                for key in _PREDICTIONS:
                    values = getattr(getattr(parts, context), key)
                    if values is not None:
                        getattr(panel, key)[k, valid] = values[selected]
    result = MutationCycleRobustness(
        configurations=labels,
        reference_configuration=first_label,
        reference_atoms=atoms,
        mapped_atoms=mapped,
        pairs=np.column_stack((atoms[i], atoms[j])),
        **panels,
        zero_tolerance=zero_tolerance,
        inputs=inputs,
        input_attribution=credits,
        attribution=record(_OPERATION, []),
    )
    _validate(result)
    return result
