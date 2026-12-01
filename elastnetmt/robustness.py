"""Summarize paired perturbation responses across model configurations."""

from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass, field
from os import PathLike

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import read_numeric_archive
from ._private.arguments import integer, invalid
from ._private.network_analysis import (
    PerturbationResponse,
    _prs_profiles,
    divide,
    write_result_archive,
)

_ROBUSTNESS_SCHEMA = "elastnetmt.prs_robustness@1"
_ATOM_AXES = ("reference_atoms", "member_atoms", "source_atoms", "member_source_atoms")
_FLOAT_COLUMNS = ("delta_min", "delta_max", "median_delta", "rank_min", "rank_max")
_COUNT_COLUMNS = ("positive", "negative", "zero", "top_k_count")
_ROBUSTNESS_ARRAYS = (*_ATOM_AXES, "deltas", *_FLOAT_COLUMNS, *_COUNT_COLUMNS)
_RESPONSE_UNITS = {"normalized": "dimensionless", "raw": "model response units"}


@dataclass(frozen=True)
class PRSRobustness:
    """Receiver statistics and paired changes on explicitly mapped atom axes.

    Deltas are member minus reference. Rows follow `configurations`; unavailable
    comparisons have NaN rows. Range, median and rank bounds use the finite
    observations at each receiver. Rank bounds are NaN without observations.
    """

    configurations: tuple[str, ...]
    unavailable_configurations: tuple[str, ...]
    reference_configuration: str
    reference_atoms: np.ndarray
    member_atoms: np.ndarray
    source_atoms: np.ndarray
    member_source_atoms: np.ndarray
    measure: str
    top_k: int
    deltas: np.ndarray
    delta_min: np.ndarray
    delta_max: np.ndarray
    median_delta: np.ndarray
    positive: np.ndarray
    negative: np.ndarray
    zero: np.ndarray
    rank_min: np.ndarray
    rank_max: np.ndarray
    top_k_count: np.ndarray
    reference_metadata: dict
    input_attribution: dict
    attribution: dict
    parameters: dict = field(default_factory=dict)

    def save(self, path):
        """Write paired changes, summaries and both input contexts to an NPZ."""
        write_result_archive(
            path,
            {
                "schema": _ROBUSTNESS_SCHEMA,
                "configurations": self.configurations,
                "unavailable_configurations": self.unavailable_configurations,
                "reference_configuration": self.reference_configuration,
                "measure": self.measure,
                "unit": _RESPONSE_UNITS[self.measure],
                "top_k": self.top_k,
                "reference_metadata": self.reference_metadata,
                "input_attribution": self.input_attribution,
                "attribution": self.attribution,
                "parameters": self.parameters,
            },
            **{name: getattr(self, name) for name in _ROBUSTNESS_ARRAYS},
        )

    @classmethod
    def load(cls, path):
        """Read the original paired statistics and attribution without a model."""
        arrays, metadata = read_numeric_archive(
            path, _ROBUSTNESS_SCHEMA, _ROBUSTNESS_ARRAYS
        )
        labels = metadata.get("configurations")
        missing = metadata.get("unavailable_configurations")
        reference = metadata.get("reference_configuration")
        measure = metadata.get("measure")
        top_k = metadata.get("top_k")
        dict_fields = (
            "reference_metadata",
            "input_attribution",
            "attribution",
            "parameters",
        )
        if (
            not isinstance(labels, list)
            or not labels
            or not all(isinstance(label, str) and label.strip() for label in labels)
            or len(set(labels)) != len(labels)
            or not isinstance(missing, list)
            or not all(isinstance(label, str) and label in labels for label in missing)
            or len(set(missing)) != len(missing)
            or reference not in labels
            or reference in missing
            or not isinstance(measure, str)
            or measure not in _RESPONSE_UNITS
            or metadata.get("unit") != _RESPONSE_UNITS[measure]
            or type(top_k) is not int
            or top_k < 1
            or not all(isinstance(metadata.get(name), dict) for name in dict_fields)
        ):
            invalid(
                "path",
                "the original configuration, measure and units for PRS robustness",
            )
        for name in _ATOM_AXES:
            _axis_index(arrays[name], "path")
        n_receivers = len(arrays["reference_atoms"])
        deltas = arrays["deltas"]
        if (
            len(arrays["member_atoms"]) != n_receivers
            or len(arrays["source_atoms"]) != len(arrays["member_source_atoms"])
            or deltas.shape != (len(labels), n_receivers)
            or deltas.dtype.kind != "f"
            or np.isinf(deltas).any()
            or not np.isnan(deltas[[labels.index(label) for label in missing]]).all()
            or any(
                arrays[name].shape != (n_receivers,)
                or arrays[name].dtype.kind != "f"
                or np.isinf(arrays[name]).any()
                for name in _FLOAT_COLUMNS
            )
            or any(
                arrays[name].shape != (n_receivers,)
                or arrays[name].dtype.kind not in "iu"
                or np.any(arrays[name] < 0)
                or np.any(arrays[name] > len(labels) - len(missing))
                for name in _COUNT_COLUMNS
            )
        ):
            invalid("path", "paired response statistics on the recorded atom axes")
        return cls(
            **arrays,
            configurations=tuple(labels),
            unavailable_configurations=tuple(missing),
            reference_configuration=reference,
            measure=measure,
            top_k=top_k,
            **{name: metadata[name] for name in dict_fields},
        )

    @property
    def observed(self):
        """Number of finite paired changes at each receiver."""
        return self.positive + self.negative + self.zero

    @property
    def undefined(self):
        """Number of available pairs with an undefined change at each receiver."""
        return (
            len(self.configurations)
            - len(self.unavailable_configurations)
            - self.observed
        )

    @property
    def top_k_fraction(self):
        """Fraction of finite observations with a nonzero change ranked in the top k."""
        return divide(self.top_k_count, self.observed)

    def rows(self):
        """Yield one JSON/CSV-friendly dictionary per mapped receiver."""
        observed, undefined, fractions = (
            self.observed,
            self.undefined,
            self.top_k_fraction,
        )
        for i, (reference, member) in enumerate(
            zip(self.reference_atoms, self.member_atoms, strict=True)
        ):
            yield {
                "reference_atom": int(reference),
                "member_atom": int(member),
                "delta_min": _number(self.delta_min[i], float),
                "delta_max": _number(self.delta_max[i], float),
                "median_delta": _number(self.median_delta[i], float),
                "positive": int(self.positive[i]),
                "negative": int(self.negative[i]),
                "zero": int(self.zero[i]),
                "observed": int(observed[i]),
                "undefined": int(undefined[i]),
                "rank_min": _number(self.rank_min[i], int),
                "rank_max": _number(self.rank_max[i], int),
                "top_k_count": int(self.top_k_count[i]),
                "top_k_fraction": _number(fractions[i], float),
            }


def _number(value, cast):
    return cast(value) if np.isfinite(value) else None


def _read_response(value, name, label):
    response = (
        PerturbationResponse.load(value)
        if isinstance(value, (str, PathLike))
        else value
    )
    if not isinstance(response, PerturbationResponse):
        invalid(name, f"a PerturbationResponse, archive path or None for {label!r}")
    return response


def _axis_index(atoms, name):
    atoms = np.asarray(atoms)
    if (
        atoms.ndim != 1
        or atoms.dtype.kind not in "iu"
        or not atoms.size
        or np.any(atoms < 0)
        or np.any(atoms > np.iinfo(np.int64).max)
        or np.unique(atoms).size != atoms.size
    ):
        invalid(name, "a nonempty axis of unique nonnegative atom indices")
    return {atom: index for index, atom in enumerate(atoms.tolist())}


def _ordered_positions(atoms, expected, requested, name):
    index = _axis_index(atoms, name)
    if index.keys() != set(expected):
        invalid(name, "the same mapped sources and receivers in every configuration")
    return [index[atom] for atom in requested]


def _mapped_atoms(source, receiver, atom_map):
    atoms = set(source) | set(receiver)
    if atom_map is None:
        return source, receiver
    if not isinstance(atom_map, Mapping) or not atoms <= atom_map.keys():
        invalid("atom_map", "a mapping covering all reference sources and receivers")
    mapped = {atom: integer(atom_map[atom], "atom_map") for atom in atoms}
    if len(set(mapped.values())) != len(atoms):
        invalid("atom_map", "a one-to-one correspondence on the compared axes")
    return [mapped[atom] for atom in source], [mapped[atom] for atom in receiver]


def _mapped_matrix(response, sources, receivers, selected, attribute, name):
    rows = _ordered_positions(
        response.source_atoms, sources, selected, f"{name} sources"
    )
    columns = _ordered_positions(
        response.receiver_atoms, receivers, receivers, f"{name} receivers"
    )
    return np.asarray(getattr(response, attribute)[np.ix_(rows, columns)], dtype=float)


@signal(tags=["enm", "response", "robustness"])
@arg_digest()
def summarize_prs_robustness(
    reference_responses,
    member_responses,
    *,
    atom_map=None,
    source_atoms=None,
    measure="normalized",
    top_k=10,
    skip_digestion=False,
):
    """Compare per-receiver PRS sensitivity across a labeled grid.

    Both mappings use the same nonempty string labels. Each value is a
    `PerturbationResponse`, its portable NPZ path, or None for an unavailable
    response. At least one pair is required. The first complete reference sets
    the output atom order and viewer geometry. All complete pairs must share
    the same source and receiver sets within each member.

    Supply `atom_map` from original reference atom indices to member atom indices
    for independently indexed, already matched structures. Omit it for a
    common atom axis. `source_atoms` restricts the sources using original
    reference atom indices. For each receiver the change is averaged over
    matched finite entries, with same-atom pairs excluded.

    Use `measure="normalized"` for self-normalized matrices or `measure="raw"`
    for responses in a common spring and force convention. Rank is by absolute
    change within each configuration; ties share rank. Only nonzero changes
    count as top-k hits. Fractions use each receiver's finite observations.
    """
    from . import _rust

    if (
        not isinstance(reference_responses, Mapping)
        or not reference_responses
        or any(
            not isinstance(key, str) or not key.strip() for key in reference_responses
        )
    ):
        invalid("reference_responses", "a nonempty mapping with configuration labels")
    if (
        not isinstance(member_responses, Mapping)
        or member_responses.keys() != reference_responses.keys()
    ):
        invalid("member_responses", "the same configuration labels as the reference")
    if measure not in ("normalized", "raw"):
        invalid("measure", "normalized or raw")

    labels = tuple(reference_responses)
    available = {
        i: label
        for i, label in enumerate(labels)
        if reference_responses[label] is not None
        and member_responses[label] is not None
    }
    if not available:
        invalid("member_responses", "at least one complete reference–member pair")

    first_label = next(iter(available.values()))
    first = _read_response(
        reference_responses[first_label], "reference_responses", first_label
    )
    ref_sources = list(_axis_index(first.source_atoms, "reference source atoms"))
    ref_receivers = list(_axis_index(first.receiver_atoms, "reference receiver atoms"))
    mem_sources, mem_receivers = _mapped_atoms(ref_sources, ref_receivers, atom_map)
    selected = (
        ref_sources
        if source_atoms is None
        else list(_axis_index(source_atoms, "source_atoms"))
    )
    by_source = dict(zip(ref_sources, mem_sources, strict=True))
    if not set(selected) <= by_source.keys():
        invalid("source_atoms", "a subset of the reference response source atoms")
    mem_selected = [by_source[atom] for atom in selected]
    ref_source_axis = np.asarray(selected, dtype=np.int64)
    ref_receiver_axis = np.asarray(ref_receivers, dtype=np.int64)
    deltas = np.full((len(labels), len(ref_receivers)), np.nan)
    input_attribution = {}
    inputs = {}
    attribute = "matrix" if measure == "normalized" else "raw"
    for i, label in available.items():
        ref = (
            first
            if label == first_label
            else _read_response(
                reference_responses[label], "reference_responses", label
            )
        )
        mem = _read_response(member_responses[label], "member_responses", label)
        if measure == "normalized" and not (ref.normalized and mem.normalized):
            invalid("measure", f"self-normalized responses for configuration {label!r}")
        paired = _mapped_matrix(
            mem,
            mem_sources,
            mem_receivers,
            mem_selected,
            attribute,
            f"member {label!r}",
        )
        paired -= _mapped_matrix(
            ref, ref_sources, ref_receivers, selected, attribute, f"reference {label!r}"
        )
        deltas[i] = _prs_profiles(paired, ref_source_axis, ref_receiver_axis)[1]
        input_attribution[label] = {
            "reference": deepcopy(ref.attribution),
            "member": deepcopy(mem.attribution),
        }
        inputs[label] = {
            role: {
                "model": deepcopy(response.metadata),
                "n_modes": response.n_modes,
                "total_modes": response.total_modes,
            }
            for role, response in (("reference", ref), ("member", mem))
        }

    ranges, counts = _rust.summarize_response_deltas(
        deltas, min(top_k, len(ref_receivers))
    )
    positive, negative, zero, rank_min, rank_max, top_k_count = counts.T
    delta_min, delta_max, median_delta = ranges.T
    return PRSRobustness(
        configurations=labels,
        unavailable_configurations=tuple(
            label for i, label in enumerate(labels) if i not in available
        ),
        reference_configuration=first_label,
        reference_atoms=ref_receiver_axis,
        member_atoms=np.asarray(mem_receivers, dtype=np.int64),
        source_atoms=ref_source_axis,
        member_source_atoms=np.asarray(mem_selected, dtype=np.int64),
        measure=measure,
        top_k=top_k,
        deltas=deltas,
        delta_min=delta_min,
        delta_max=delta_max,
        median_delta=median_delta,
        positive=positive,
        negative=negative,
        zero=zero,
        rank_min=np.where(rank_min > 0, rank_min, np.nan),
        rank_max=np.where(rank_max > 0, rank_max, np.nan),
        top_k_count=top_k_count,
        reference_metadata=deepcopy(first.metadata),
        input_attribution=input_attribution,
        attribution=record("summarize_prs_robustness", ["PRS"]),
        parameters={"inputs": inputs, "unit": _RESPONSE_UNITS[measure]},
    )
