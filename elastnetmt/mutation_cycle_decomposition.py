"""Separate contact, relaxation and inversion effects in mutation cycles."""

from dataclasses import dataclass
from os import PathLike

import numpy as np
from argdigest import arg_digest
from pyunitwizard.record import QuantityRecord
from smonitor import signal

from ._ackredit import record
from ._private.archive import numeric_digest, read_numeric_archive
from ._private.arguments import invalid
from ._private.cycle_stiffness import (
    additive,
    analyze,
    axes,
    check_operator,
    common_geometry,
    graphs,
)
from ._private.network_analysis import write_result_archive
from ._private.smonitor import DegenerateNetworkError, InvalidSpectrumError
from ._pyunitwizard import puw
from .contact_changes import _check_matrix
from .model import AnisotropicNetworkModel
from .partner_mutation_cycle import _CONTEXTS, _STATES, PartnerMutationCycle, _cycle
from .springs import scalar

_PREDICTIONS = ("relaxed_additive_operator", "spring_prediction", "operator_prediction")
_FIELDS = (*_STATES, *_PREDICTIONS)
_TERMS = (
    "raw_contribution",
    "relaxation_contribution",
    "inversion_contribution",
    "stiffness_contribution",
)
_STATUSES = ("available", "extra_zero_modes", "invalid_spectrum")


def _difference(left, right):
    return None if left is None or right is None else left - right


def _check_credits(credits):
    if (
        not isinstance(credits, dict)
        or credits.get("operation") != "decompose_mutation_cycle"
    ):
        invalid("path", "the recorded mutation cycle decomposition credits")


class _PairContributions:
    """Shared arithmetic on square native matrices and mapped pair columns."""

    @property
    def observed_cycle(self):
        """Measured double minus the additive prediction in response space."""
        return _cycle(self.measurements)

    @property
    def raw_contribution(self):
        """Change from replacing additive raw springs with the measured double."""
        return _difference(self.measurements["double"], self.spring_prediction)

    @property
    def relaxation_contribution(self):
        """Change from adding spring changes before versus after relaxation."""
        return _difference(self.spring_prediction, self.operator_prediction)

    @property
    def inversion_contribution(self):
        """Change from adding operator changes before versus after inversion."""
        return _difference(self.operator_prediction, additive(self.measurements))

    @property
    def stiffness_contribution(self):
        """Combined contribution of raw springs and relaxation, if resolvable."""
        return _difference(self.measurements["double"], self.operator_prediction)


@dataclass(frozen=True)
class CycleStiffness(_PairContributions):
    """Stiffness and pair responses for one of the two mechanical contexts.

    The dictionaries ``operators``, ``retained_atoms``, ``eliminated_atoms``
    and ``measurements`` use reference, single_a, single_b and double keys.
    The first two describe the common receptor axis. Measurements and
    predicted responses use the original reporter axis. ``spring_prediction``
    is the double response after adding raw spring changes and relaxing.
    ``operator_prediction`` adds changes in already relaxed operators before
    inversion. Each has a separate status. Missing predictions are None.
    """

    retained_atoms: dict
    eliminated_atoms: dict
    operators: dict
    measurements: dict
    relaxed_additive_operator: np.ndarray | None
    spring_prediction: np.ndarray | None
    operator_prediction: np.ndarray | None
    spring_status: str
    operator_status: str

    @property
    def additive_operator(self):
        """Double predicted by adding the two changes in effective stiffness."""
        return additive(self.operators)

    @property
    def operator_cycle(self):
        """Measured double minus the additive effective operator."""
        return self.operators["double"] - self.additive_operator


def _context(cycle, context, axis, data, frame=None):
    n = len(axis.retained["reference"])
    xyz = None if frame is None else frame[:n]
    size = n if xyz is None else 3 * n
    support = axis.reporters >= 0
    spring = data["spring_status"]
    operator = data["operator_status"]
    if (
        spring not in (*_STATUSES, "negative_spring", "incomplete_map")
        or operator not in _STATUSES
        or (spring == "incomplete_map") != (not axis.complete)
        or (spring == "available") != (data["relaxed_additive_operator"] is not None)
        or (spring == "available") != (data["spring_prediction"] is not None)
        or (operator == "available") != (data["operator_prediction"] is not None)
    ):
        invalid(
            "path", "predictions consistent with the recorded stiffness diagnostics"
        )
    for value in (*data["operators"].values(), data["relaxed_additive_operator"]):
        if value is not None:
            if value.shape != (size, size) or value.dtype.kind != "f":
                invalid("path", "a square operator on the shared receptor")
            check_operator(value, xyz)
    for key in ("spring_prediction", "operator_prediction"):
        if data[key] is not None:
            _check_matrix(data[key], support)
    return CycleStiffness(
        retained_atoms=axis.retained,
        eliminated_atoms=axis.eliminated,
        measurements=getattr(cycle, context),
        **data,
    )


@dataclass(frozen=True)
class MutationCycleDecomposition:
    """Contributions to a partner effect measured in inverse model spring units.

    ``cycle`` preserves all native graphs and partial reporter maps.
    ``without_partner`` and ``with_partner`` expose the corresponding
    :class:`~elastnetmt.CycleStiffness` results. A contribution needs the
    relevant prediction in both contexts. Unavailable terms are None,
    while missing individual reporter pairs have NaN entries in matrices.
    """

    cycle: PartnerMutationCycle
    without_partner: CycleStiffness
    with_partner: CycleStiffness
    attribution: dict
    reference_coordinates: object = None

    _schema = "elastnetmt.mutation_cycle_decomposition@1"

    @property
    def effect_cycle(self):
        """Observed signed cycle of the partner effect on the reporter axis."""
        return self.cycle.effect_cycle

    def _contrast(self, name):
        return _difference(
            getattr(self.with_partner, name), getattr(self.without_partner, name)
        )

    @property
    def raw_contribution(self):
        """With-minus-without difference from nonadditive raw springs."""
        return self._contrast("raw_contribution")

    @property
    def relaxation_contribution(self):
        """With-minus-without difference from static relaxation."""
        return self._contrast("relaxation_contribution")

    @property
    def inversion_contribution(self):
        """With-minus-without difference from inversion of effective operators."""
        return self._contrast("inversion_contribution")

    @property
    def stiffness_contribution(self):
        """Combined raw and relaxation term, also available on partial maps."""
        return self._contrast("stiffness_contribution")

    def rows(self):
        """Yield original pair identities, observed effects and signed contributions."""
        terms = {key: getattr(self, key) for key in _TERMS}
        size = len(self.cycle.reference_atoms)
        indices = ((i, j) for i in range(size) for j in range(i + 1, size))
        for (i, j), observed in zip(indices, self.cycle.rows(), strict=True):
            yield dict(
                pairs=observed["pairs"],
                effect_cycle=observed["effect_cycle"],
                **{
                    key: None
                    if value is None or not np.isfinite(value[i, j])
                    else float(value[i, j])
                    for key, value in terms.items()
                },
            )

    def save(self, path):
        """Save the decomposition and its original cycle to a new NPZ file."""
        arrays, meta = self._archive_data()
        meta["digest"] = numeric_digest(meta, arrays)
        write_result_archive(path, meta, **arrays)

    def _archive_data(self):
        """Validate the same axes and predictions for export and reuse in memory."""
        _check_credits(self.attribution)
        source, source_meta = self.cycle._archive_data()
        arrays = {"cycle_" + key: value for key, value in source.items()}
        meta = dict(
            schema=self._schema, cycle=source_meta, attribution=self.attribution
        )
        xyz = None
        if self.reference_coordinates is not None:
            xyz = puw.get_value(self.reference_coordinates, to_unit="nm")
            meta["reference_coordinates"] = QuantityRecord.from_quantity(
                self.reference_coordinates,
                field="mutation_cycle.reference_coordinates",
                unit="nm",
            ).to_dict()
        for context in _CONTEXTS:
            result = getattr(self, context)
            networks = graphs(self.cycle, context)
            axis = axes(self.cycle, networks)
            frame = common_geometry(self.cycle, networks, axis, xyz)
            meta[context] = dict(
                spring_status=result.spring_status,
                operator_status=result.operator_status,
            )
            fields = {name: getattr(result, name) for name in _PREDICTIONS}
            _context(
                self.cycle,
                context,
                axis,
                dict(**meta[context], operators=result.operators, **fields),
                frame,
            )
            measurements = getattr(self.cycle, context)
            for name in _STATES:
                if not np.array_equal(
                    measurements[name], result.measurements[name], equal_nan=True
                ):
                    invalid("path", "matching native fluctuation measurements")
                if not np.array_equal(
                    axis.retained[name], result.retained_atoms[name]
                ) or not np.array_equal(
                    axis.eliminated[name], result.eliminated_atoms[name]
                ):
                    invalid("path", "matching retained and eliminated atom axes")
            for key, value in {**result.operators, **fields}.items():
                arrays[f"{context}_{key}"] = np.empty(0) if value is None else value
        return arrays, meta

    @classmethod
    def load(cls, path):
        """Restore the source graphs, operators and predictions without new solves."""
        fields = ["cycle_" + name for name in PartnerMutationCycle._fields]
        fields.extend(f"{context}_{key}" for context in _CONTEXTS for key in _FIELDS)
        arrays, meta = read_numeric_archive(path, cls._schema, fields)
        _check_credits(meta.get("attribution"))
        digest = meta.pop("digest", None)
        if any(
            v.dtype.kind not in "iuf" for v in arrays.values()
        ) or digest != numeric_digest(meta, arrays):
            invalid(
                "path",
                "the recorded mutation cycle, operators, predictions and credits",
            )
        source = {k: arrays["cycle_" + k] for k in PartnerMutationCycle._fields}
        cycle = PartnerMutationCycle._from_archive(source, meta.get("cycle"))
        coordinates = xyz = None
        if "reference_coordinates" in meta:
            coordinates = QuantityRecord.from_dict(
                meta["reference_coordinates"]
            ).to_quantity(
                field="mutation_cycle.reference_coordinates",
                unit="nm",
                dimensionality={"[L]": 1},
            )
            xyz = puw.get_value(coordinates, to_unit="nm")
        results = {}
        for context in _CONTEXTS:
            networks = graphs(cycle, context)
            axis = axes(cycle, networks)
            frame = common_geometry(cycle, networks, axis, xyz)
            data = meta[context].copy()
            data["operators"] = {key: arrays[f"{context}_{key}"] for key in _STATES}
            for key in _PREDICTIONS:
                block = arrays[f"{context}_{key}"]
                data[key] = None if block.shape == (0,) else block
            results[context] = _context(cycle, context, axis, data, frame)
        return cls(
            cycle=cycle,
            **results,
            attribution=meta["attribution"],
            reference_coordinates=coordinates,
        )


@signal(tags=["enm", "partner", "mutation", "reduction"])
@arg_digest()
def decompose_mutation_cycle(
    cycle, *, reference_model=None, dense_memory_mib=256, skip_digestion=False
):
    """Separate spring, relaxation and inversion terms in a partner cycle.

    Retain every receptor site shared by the four preparations. Relax
    all other nodes of each native graph by Schur complement. Check
    the measured pair fluctuations against the reduced operators. Then
    predict the double substitution first by adding raw spring changes
    and separately by adding the changes in effective receptor stiffness.

    Parameters
    ----------
    cycle : PartnerMutationCycle or str
        A complete positive-mode GNM or ANM cycle from
        ``compare_partner_mutation_cycle``, or the path to its saved NPZ file.
        Both strings and ``os.PathLike`` objects are accepted.
    reference_model : AnisotropicNetworkModel, optional
        Required for ANM only. Provides the original complex node coordinates
        for reconstructing the directional Hessians. Every native graph must
        have identical mapped node coordinates and complete correspondence.
    dense_memory_mib : float, default=256
        Budget in MiB for the estimated dense workspace and result arrays.
        Input archives and the source cycle require additional memory.
    skip_digestion : bool, default=False
        Reserved for internal use.

    Returns
    -------
    MutationCycleDecomposition
        Measured operators, predictions and signed contributions.
        Each term uses the original reporter order. A failed additive
        prediction leaves its dependent contributions unavailable.

    Raises
    ------
    elastnetmt.ArgumentError
        Unsupported model, incomplete spectrum or insufficient budget.
    elastnetmt.InvalidSpectrumError
        A native reduction is invalid or fails to reproduce a measurement.
    elastnetmt.DegenerateNetworkError
        A native receptor has additional zero modes.

    Notes
    -----
    The raw prediction needs a full bijection of the nodes in that
    context and nonnegative predicted springs. Each inverted prediction
    must be stable with the constant GNM null mode or all six rigid ANM
    modes. The ANM receptor operators use interleaved xyz components on
    the shared alignment sites. The results describe
    this particular order of operations in the mechanical model.

    Examples
    --------
    Inspect a saved eight-graph comparison.

    .. code-block:: python

        result = enm.decompose_mutation_cycle("mutation_cycle.npz")
        print(result.with_partner.spring_status)
        print(next(result.rows()))
    """
    if isinstance(cycle, (str, PathLike)):
        cycle = PartnerMutationCycle.load(cycle)
    if not isinstance(cycle, PartnerMutationCycle):
        invalid("cycle", "a PartnerMutationCycle or its archive path")
    budget = scalar(dense_memory_mib, "dense_memory_mib")
    cycle._archive_data()
    native = graphs(cycle, "with_partner")
    cartesian = cycle.alignment_atoms is not None
    xyz = None
    if cartesian:
        if type(reference_model) is not AnisotropicNetworkModel or not np.array_equal(
            reference_model.atom_indices, native["reference"].atoms
        ):
            invalid("cycle", "the original ANM reference_model in node order")
        xyz = reference_model._coordinates().copy()
    elif reference_model is not None:
        invalid("reference_model", "None for a scalar cycle")
    dim = 3 if cartesian else 1
    n = dim * max(len(graph.atoms) for graph in native.values())
    shared = dim * len(axes(cycle, native).retained["reference"])
    p = len(cycle.reference_atoms)
    if 8 * (10 * n * n + 18 * shared * shared + 8 * p * p) > budget * 2**20:
        invalid("dense_memory_mib", "a budget covering dense reduction and predictions")
    results = {}
    for context in _CONTEXTS:
        networks = native if context == "with_partner" else graphs(cycle, context)
        axis = axes(cycle, networks)
        frame = common_geometry(cycle, networks, axis, xyz)
        try:
            data = analyze(networks, axis, getattr(cycle, context), frame)
            results[context] = _context(cycle, context, axis, data, frame)
        except (InvalidSpectrumError, DegenerateNetworkError) as exc:
            exc.add_note(f"Mutation cycle context: {context}")
            raise
    return MutationCycleDecomposition(
        cycle=cycle,
        **results,
        attribution=record(
            "decompose_mutation_cycle", ["ANM" if cartesian else "GNM", "VSA"]
        ),
        reference_coordinates=None if xyz is None else puw.quantity(xyz, "nm"),
    )
