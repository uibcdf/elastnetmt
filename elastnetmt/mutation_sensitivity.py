"""Distinguish changes in springs, relaxed stiffness and mapped reporters."""

from os import PathLike

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.arguments import invalid
from .contact_changes import ContactChangeComparison, _union, _weights_by_pair
from .mutation_cycle_decomposition import MutationCycleDecomposition
from .partner_fluctuations import PartnerFluctuationComparison
from .partner_mutation_cycle import _CONTEXTS, PartnerMutationCycle

_EDITS = (
    ("single_a", "reference", "single_a"),
    ("single_a", "single_b", "double"),
    ("single_b", "reference", "single_b"),
    ("single_b", "single_a", "double"),
)


def _comparison_rows(source):
    """Keep each native edge even when it has no reference counterpart."""
    if isinstance(source, ContactChangeComparison):
        source._check()
        yield (
            "network",
            "variant",
            "reference",
            "variant",
            source._edges(),
            source.delta,
            None,
        )
        return
    if isinstance(source, PartnerFluctuationComparison):
        source._archive_data()
        for context in _CONTEXTS:
            data = getattr(source, context)
            yield (
                context,
                "variant",
                "reference",
                "variant",
                data._edges(),
                data.delta,
                None,
            )
        return
    parts = source if isinstance(source, MutationCycleDecomposition) else None
    cycle = source if parts is None else parts.cycle
    if not isinstance(cycle, PartnerMutationCycle):
        invalid(
            "comparison",
            "a contact change, partner fluctuation, mutation cycle or decomposition",
        )
    source._archive_data()
    for context in _CONTEXTS:
        measurements = getattr(cycle, context)
        operators = None if parts is None else getattr(parts, context).operators
        ref = getattr(cycle.single_a, context)
        maps = {
            "reference": {
                atom: atom for atom in ref.reference_metadata["node_map"]["atom_index"]
            }
        }
        weights = {
            "reference": _weights_by_pair(ref.reference_edges, ref.reference_weights)
        }
        for name in ("single_a", "single_b", "double"):
            data = getattr(getattr(cycle, name), context)
            maps[name] = data.atom_map
            weights[name] = _weights_by_pair(data.variant_edges, data.variant_weights)
        for edit, start, end in _EDITS:
            mapping = {
                a: maps[end][i] for i, a in maps[start].items() if i in maps[end]
            }
            edges = _union(weights[start], weights[end], mapping)
            delta = measurements[end] - measurements[start]
            op = None if operators is None else operators[end] - operators[start]
            yield context, edit, start, end, edges, delta, op


def _summary(edges, delta, operator, tolerance):
    counts = dict.fromkeys(
        (
            "gained",
            "lost",
            "reweighted",
            "unchanged",
            "unmapped_reference",
            "unmapped_variant",
        ),
        0,
    )
    peak = None
    for _, _, before, after, status in edges:
        if before is not None and after is not None:
            change = abs(after - before)
            peak = max(change, peak or 0.0)
            if status in ("strengthened", "weakened"):
                status = "reweighted" if change > tolerance else "unchanged"
        counts[status] += 1
    gaps = counts["unmapped_reference"] + counts["unmapped_variant"]
    values = delta[np.triu_indices(len(delta), 1)]
    valid = np.isfinite(values)
    shifts = np.abs(values[valid])
    changed = int(np.count_nonzero(shifts > tolerance))
    op_max = None if operator is None else float(np.max(np.abs(operator)))
    # A zero over the available pairs cannot rule out changes on missing ones.
    if changed:
        outcome = "response_changed"
    elif not valid.all() or not len(shifts) or gaps:
        outcome = "incomplete"
    elif op_max is not None and op_max > tolerance:
        outcome = "unchanged_reporters"
    elif counts["gained"] + counts["lost"] + counts["reweighted"]:
        outcome = "unchanged_operator" if op_max is not None else "unchanged_reporters"
    else:
        outcome = "unchanged_weights"
    return dict(
        **counts,
        compared_edges=sum(counts.values()) - gaps,
        unavailable_edges=gaps,
        max_abs_weight_change=peak,
        max_abs_operator_change=op_max,
        compared_pairs=len(shifts),
        missing_pairs=len(values) - len(shifts),
        changed_pairs=changed,
        max_abs_response_change=float(shifts.max()) if len(shifts) else None,
        outcome=outcome,
    )


def _cycle_counts(first, second, tolerance):
    """Compare the same edit on its two backgrounds, once per unordered pair."""
    upper = np.triu_indices(len(first), 1)
    a, b = first[upper], second[upper]
    valid = np.isfinite(a) & np.isfinite(b)
    nonzero = (np.abs(a) > tolerance) & (np.abs(b) > tolerance)
    return dict(
        cycle_compared_pairs=int(valid.sum()),
        cancelled_pairs=int(
            np.count_nonzero(valid & nonzero & (np.abs(a - b) <= tolerance))
        ),
    )


@signal(tags=["enm", "mutation", "sensitivity"])
@arg_digest()
def summarize_mutation_sensitivity(
    comparison, *, reporter_atoms=None, zero_tolerance=1e-8
):
    """Identify where each substitution first loses a measurable effect.

    Parameters
    ----------
    comparison : ContactChangeComparison, PartnerFluctuationComparison, PartnerMutationCycle, MutationCycleDecomposition or ``path``
        A complete comparison or its saved archive. A decomposition also
        supplies the statically relaxed operators. No new modes are solved.
    reporter_atoms : list of int, numpy.ndarray or None, default=None
        Two distinct original atom indices on the reference reporter
        axis. Include the directed edit's signed change for this pair.
        Select the equivalent atoms explicitly for each preparation.
    zero_tolerance : float, default=1e-8
        Nonnegative absolute threshold in each reported model scale.
        Edge presence is exact. Weights and operators use normalized spring
        units and pair fluctuations use inverse model spring units.

    Returns
    -------
    list of dict
        One row per context and edit. A double cycle gives four contrasts
        with and four without the partner. Counts include both unmapped
        native edge sets. Each edge count uses the union of the two
        graphs in that contrast. Missing maxima are None. A nonzero observed
        change is retained even on partial support.
        In a cycle, both rows for one edit share the same
        ``cycle_compared_pairs`` and ``cancelled_pairs`` counts. The latter
        counts nonzero changes on both backgrounds that agree to tolerance
        and therefore cancel in the cycle. Do not add the two counts.
        With a requested pair, ``reporter_change`` is end minus start,
        or None for a missing measurement. ``reporter_direction`` is
        increase, decrease, unresolved or unavailable. A response within
        the tolerance is unresolved even if its signed value is retained.

    Notes
    -----
    The outcome identifies the deepest observed change. Unchanged weights
    alone do not certify identical ANM directions. An unchanged operator
    despite different weights can reflect cancellation or a mechanically
    silent branch. A null reporter result is specific to the measured
    pairs. Inspect both comparisons for each edit before interpreting
    a vanishing double cycle. Original provenance stays on the input.

    Examples
    --------
    Read all eight contrasts from a previously saved decomposition.

    .. code-block:: python

        for row in enm.summarize_mutation_sensitivity("decomposition.npz"):
            print(row["context"], row["start"], row["end"], row["outcome"])
    """
    if isinstance(comparison, (str, PathLike)):
        from .archives import load_result

        comparison = load_result(comparison)
    rows = []
    pending = {}
    pair = None
    for context, edit, start, end, edges, delta, op in _comparison_rows(comparison):
        row = dict(
            context=context,
            edit=edit,
            start=start,
            end=end,
            zero_tolerance=zero_tolerance,
            **_summary(edges, delta, op, zero_tolerance),
        )
        if reporter_atoms is not None:
            if pair is None:
                source = (
                    comparison.cycle
                    if isinstance(comparison, MutationCycleDecomposition)
                    else comparison
                )
                axis = source.reference_atoms.tolist()
                if (
                    isinstance(reporter_atoms, str)
                    or len(reporter_atoms) != 2
                    or reporter_atoms[0] == reporter_atoms[1]
                    or any(i not in axis for i in reporter_atoms)
                ):
                    invalid(
                        "reporter_atoms",
                        "two different original atoms on the reference reporter axis",
                    )
                pair = tuple(axis.index(i) for i in reporter_atoms)
            value = float(delta[pair])
            direction = "unavailable"
            if np.isfinite(value):
                direction = (
                    "unresolved"
                    if abs(value) <= zero_tolerance
                    else "increase"
                    if value > 0
                    else "decrease"
                )
            row.update(
                reporter_atoms=reporter_atoms.tolist(),
                reporter_change=value if np.isfinite(value) else None,
                reporter_direction=direction,
            )
        rows.append(row)
        if edit != "variant":
            key = (context, edit)
            if key in pending:
                prior, first = pending.pop(key)
                counts = _cycle_counts(first, delta, zero_tolerance)
                row.update(counts)
                prior.update(counts)
            else:
                pending[key] = row, delta
    return rows
