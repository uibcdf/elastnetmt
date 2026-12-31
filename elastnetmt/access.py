"""Count site accessibility observations on a sampled conformation tree."""

from collections.abc import Mapping

from argdigest import arg_digest
from smonitor import signal

from ._private.arguments import integer, invalid


def _pairs(rows, name):
    if isinstance(rows, Mapping):
        rows = rows.items()
    try:
        for first, second in rows:
            yield first, second
    except (ValueError, TypeError):
        invalid(name, "an iterable of pairs")


@signal(tags=["enm", "sampling", "access"])
@arg_digest()
def summarize_sampled_access(parents, observations, *, unresolved_edges=()):
    """Summarize one mapped site, view and probe over a sampled tree.

    Parameters
    ----------
    parents : ``sequence of int``
        Parent indices as in `SampledConformations.parents`. Structure 0
        is the reference (-1). Every other parent precedes its child.
    observations : ``mapping`` or ``iterable of pairs``
        One (structure_index, state) per measured structure, including
        the reference when available. Use "open", "closed" or "unknown".
        Missing indices stay unknown. Repeated indices raise an error.
        Resolve component and mouth identities before calling.
    unresolved_edges : ``iterable of pairs``, optional
        (parent, child) edges without reliable correspondence. These
        transitions stay unknown even with both endpoints measured.

    Returns
    -------
    dict
        Counts, coverage, conditional open fraction and worst/best open
        fraction bounds over all non-reference structures. Undefined
        fractions are None. Transitions include edges from the reference.
        These describe sampling coverage. They have no time or population
        interpretation.
    """
    summary, _ = _summarize(parents, observations, unresolved_edges)
    return summary


def _summarize(parents, observations, unresolved_edges):
    try:
        lineage = tuple(parents)
    except TypeError:
        invalid("parents", "a sequence of parent indices")
    if not lineage or integer(lineage[0], "parents", -1) != -1:
        invalid("parents", "one reference at structure zero with parent -1")
    edges = []
    for child, parent in enumerate(lineage[1:], start=1):
        parent = integer(parent, "parents")
        if parent >= child:
            invalid("parents", "an earlier parent for each non-reference structure")
        edges.append((parent, child))

    states = {}
    for index, state in _pairs(observations, "observations"):
        index = integer(index, "observations")
        if index >= len(lineage) or index in states:
            invalid("observations", "distinct structure indices on the sampled axis")
        if not isinstance(state, str) or state not in ("open", "closed", "unknown"):
            invalid("observations", "open, closed or unknown")
        states[index] = state

    unresolved = set()
    for parent, child in _pairs(unresolved_edges, "unresolved_edges"):
        edge = (
            integer(parent, "unresolved_edges"),
            integer(child, "unresolved_edges", 1),
        )
        if child >= len(lineage) or lineage[child] != parent or edge in unresolved:
            invalid("unresolved_edges", "distinct edges in the sampled tree")
        unresolved.add(edge)

    transitions = []
    counts = {"open": 0, "closed": 0, "unknown": 0}
    for parent, child in edges:
        before = states.get(parent, "unknown")
        after = states.get(child, "unknown")
        counts[after] += 1
        if (parent, child) in unresolved or "unknown" in (before, after):
            event = "unknown"
        elif after == before:
            event = "unchanged"
        else:
            event = "opening" if after == "open" else "closure"
        transitions.append({"parent": parent, "structure_index": child, "event": event})

    total = len(edges)
    measured = total - counts["unknown"]
    summary = {
        "counts": counts,
        "coverage": measured / total if total else None,
        "conditional_open_fraction": counts["open"] / measured if measured else None,
        "open_fraction_bounds": [
            counts["open"] / total,
            (counts["open"] + counts["unknown"]) / total,
        ]
        if total
        else None,
        "transitions": transitions,
    }
    return summary, states


@signal(tags=["enm", "sampling", "access"])
@arg_digest()
def compare_sampled_access(
    parents,
    observations,
    other_observations,
    *,
    unresolved_edges=(),
    other_unresolved_edges=(),
):
    """Compare two views of the same mapped site on one structure tree.

    Parameters
    ----------
    parents : ``sequence of int``
        One common lineage, with the reference at index zero.
    observations, other_observations : ``mapping`` or ``iterable of pairs``
        Structure indices and states ("open", "closed" or "unknown") for
        the first and second views. Supply aligned structure indices and
        a common probe and site definition. Missing indices stay unknown.
    unresolved_edges, other_unresolved_edges : ``iterable of pairs``, optional
        Unreliable parent-to-child correspondences in each view. These
        block transition calls within a view. If the site cannot be matched
        across views, mark the relevant observation unknown as well.

    Returns
    -------
    dict
        Two single-view summaries and one paired row per non-reference
        structure. Positive changes mean more openings in the second view.
        The conditional difference uses only matched observations. Bounds
        include every missing outcome. Persistence counts are restricted
        to structures open in the first view. All fractions describe
        coverage of the submitted sample.

    Examples
    --------
    The missing observation could have remained closed or opened.

    .. code-block:: python

        pair = enm.compare_sampled_access(
            [-1, 0, 0], {1: "open", 2: "closed"}, {1: "open"}
        )
        assert pair["difference_bounds"] == [0.0, 0.5]
    """
    try:
        lineage = tuple(parents)
    except TypeError:
        invalid("parents", "a sequence of parent indices")
    first, left = _summarize(lineage, observations, unresolved_edges)
    second, right = _summarize(lineage, other_observations, other_unresolved_edges)
    rows = []
    counts = dict(gained=0, lost=0, both_open=0, both_closed=0, unknown=0)
    persistence = dict(retained=0, lost=0, unresolved=0)
    for index, parent in enumerate(lineage[1:], 1):
        before, after = left.get(index, "unknown"), right.get(index, "unknown")
        if before == "open":
            persistence[
                {"open": "retained", "closed": "lost", "unknown": "unresolved"}[after]
            ] += 1
        if "unknown" in (before, after):
            change = "unknown"
        elif before == after:
            change = "both_" + before
        else:
            change = "gained" if after == "open" else "lost"
        rows.append(
            dict(
                structure_index=index,
                parent=int(parent),
                first=before,
                second=after,
                change=change,
            )
        )
        counts[change] += 1
    total = len(rows)
    matched = total - counts["unknown"]
    net = second["counts"]["open"] - first["counts"]["open"]
    return dict(
        first=first,
        second=second,
        pairs=rows,
        counts=counts,
        persistence=persistence,
        paired_coverage=matched / total if total else None,
        conditional_difference=(counts["gained"] - counts["lost"]) / matched
        if matched
        else None,
        difference_bounds=[
            (net - first["counts"]["unknown"]) / total,
            (net + second["counts"]["unknown"]) / total,
        ]
        if total
        else None,
    )
