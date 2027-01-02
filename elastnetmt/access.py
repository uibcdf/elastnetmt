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


def _observation_states(observations, size, name):
    states = {}
    for index, state in _pairs(observations, name):
        index = integer(index, name)
        if index >= size or index in states:
            invalid(name, "distinct structure indices on the sampled axis")
        if not isinstance(state, str) or state not in ("open", "closed", "unknown"):
            invalid(name, "open, closed or unknown")
        states[index] = state
    return states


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

    states = _observation_states(observations, len(lineage), "observations")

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
    return _compare_states(lineage, first, left, second, right)


def _compare_states(lineage, first, left, second, right):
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


@signal(tags=["enm", "sampling", "access"])
@arg_digest()
def compare_refinement_access(
    samples,
    proposal_observations,
    final_observations,
    *,
    projection_atoms=None,
    projection_distance="3 angstrom",
    projection_fit_atoms=None,
    close_distance="1 angstrom",
    relaxed_parents=None,
    relaxed_parent_structure_indices=None,
    relaxed_parent_observations=None,
    skip_digestion=False,
):
    """Pair the access state and local geometry of each retained draw.

    Parameters
    ----------
    samples : SampledConformations, str or ``os.PathLike``
        A sampled ensemble or archive with original proposal coordinates.
    proposal_observations, final_observations : dict or list of tuple
        Structure indices and open, closed or unknown states. Use the
        same independently mapped site, molecular view and probe for both
        stages. Omit failed measurements or provide unknown.
    projection_atoms, projection_distance, projection_fit_atoms, close_distance
        See `inspect_sampled_motion` for the original atom axes and units.
    relaxed_parents, relaxed_parent_structure_indices : optional
        Independently relaxed controls and the saved parent index for
        each control structure. See `inspect_sampled_motion`.
    relaxed_parent_observations : ``mapping or iterable of pairs``, optional
        Access labels at the same site, probe and view, keyed by saved
        parent index. Each index must have a control structure. Missing
        labels stay unknown.

    Returns
    -------
    dict
        Paired access counts, coverage, bounds and one record per retained
        proposal. Each record contains the draw and its local geometry
        at both stages, with the access state of its actual saved parent.
        With relaxed parents, the access report includes each control
        once under `relaxed_parents` and compares final draws with those
        controls under `final_vs_relaxed_parent`. Its coverage and bounds
        use the full draw denominator, so siblings can reuse a control.

    Notes
    -----
    The parent geometry used by a proposal is the final geometry of its
    predecessor. Paired gains and losses describe change during
    refinement and any representative dynamics. They do not estimate
    probabilities or count transitions through an intermediate pathway.
    """
    from .sampled_motion import inspect_sampled_motion

    if relaxed_parents is None and relaxed_parent_observations is not None:
        invalid(
            "relaxed_parent_observations", "independently relaxed parent structures"
        )
    motion = inspect_sampled_motion(
        samples,
        projection_atoms,
        projection_distance=projection_distance,
        projection_fit_atoms=projection_fit_atoms,
        close_distance=close_distance,
        relaxed_parents=relaxed_parents,
        relaxed_parent_structure_indices=relaxed_parent_structure_indices,
        skip_digestion=True,
    )
    if motion["proposal_coordinates_digest"] is None:
        invalid("samples", "an ensemble with original proposal coordinates")
    rows = motion["rows"]
    parents = [-1, *(row["draw"]["parent_structure_index"] for row in rows)]
    # Pair the two endpoint observations. Only the finalized parent was used
    # as a starting structure in the sampler, so do not use first-view transitions.
    previous_summary, earlier = _summarize(parents, proposal_observations, ())
    final_summary, later = _summarize(parents, final_observations, ())
    if (
        "unknown" not in (earlier.get(0, "unknown"), later.get(0, "unknown"))
        and earlier[0] != later[0]
    ):
        invalid("proposal_observations", "identical access for the shared reference")
    pair = _compare_states(parents, previous_summary, earlier, final_summary, later)
    for measured, geometry in zip(pair.pop("pairs"), rows, strict=True):
        geometry["access"] = dict(
            proposal=measured["first"],
            final=measured["second"],
            final_parent=later.get(measured["parent"], "unknown"),
            change=measured["change"],
        )
    previous_summary.pop("transitions")
    final_summary.pop("transitions")
    pair.pop("first")
    pair.pop("second")
    if relaxed_parents is not None:
        name = "relaxed_parent_observations"
        controls = _observation_states(
            () if relaxed_parent_observations is None else relaxed_parent_observations,
            len(parents),
            name,
        )
        control_indices = list(map(int, relaxed_parent_structure_indices))
        if not controls.keys() <= set(control_indices):
            invalid(name, "observations for independently relaxed parent structures")
        inherited = {
            i: controls[parent]
            for i, parent in enumerate(parents[1:], start=1)
            if parent in controls
        }
        summary, states = _summarize(parents, inherited, ())
        adjusted = _compare_states(parents, summary, states, final_summary, later)
        for measured, geometry in zip(adjusted.pop("pairs"), rows, strict=True):
            geometry["access"]["relaxed_parent"] = measured["first"]
            geometry["access"]["final_vs_relaxed_parent"] = measured["change"]
        summary.pop("transitions")
        adjusted.pop("first")
        adjusted.pop("second")
        pair["relaxed_parents"] = [
            dict(
                parent_structure_index=parent,
                control_structure_index=i,
                saved_access=later.get(parent, "unknown"),
                relaxed_access=controls.get(parent, "unknown"),
            )
            for i, parent in enumerate(control_indices)
        ]
        pair["final_vs_relaxed_parent"] = dict(relaxed_parent=summary, **adjusted)
    return dict(
        **motion,
        access=dict(
            proposal=previous_summary,
            final=final_summary,
            **pair,
        ),
    )


@signal(tags=["enm", "pockets", "access"])
@arg_digest()
def evaluate_pocket_localization(
    observations,
    *,
    top_k=3,
    distance_tolerance="5 angstrom",
    min_lining_jaccard=0.30,
    center_margin=None,
    access_state="unknown",
):
    """Keep ranked localization, point clearance and path evidence separate.

    Parameters
    ----------
    observations : ``sequence of mappings`` or None
        One row per candidate in consecutive rank order starting at 1.
        Supply rank, distance_angstrom and lining_jaccard on a common
        reference axis. An empty list means no candidates. Use None when
        localization could not be assessed.
    top_k : int, default=3
        Only these first ranks can yield a hit.
    distance_tolerance : quantity or str, default='5 angstrom'
        Maximum center distance, inclusive.
    min_lining_jaccard : float, default=0.30
        Minimum intersection over union of lining identities, inclusive.
    center_margin : quantity or str, optional
        Signed free radius minus probe radius at the reference point.
        Zero admits a tangent probe. Omit when unmeasured.
    access_state : {'open', 'closed', 'unknown'}, default='unknown'
        Independent evidence for a mapped path with the same probe.

    Returns
    -------
    dict
        The first rank passing both tests, point fit, supplied path state
        and thresholds. A geometric hit alone never implies accessibility.
    """
    from ._pyunitwizard import puw
    from .springs import scalar

    threshold = float(puw.get_value(distance_tolerance, to_unit="angstrom"))
    minimum = scalar(min_lining_jaccard, "min_lining_jaccard")
    if not 0 <= minimum <= 1:
        invalid("min_lining_jaccard", "an overlap between zero and one")
    if access_state not in ("open", "closed", "unknown"):
        invalid("access_state", "open, closed or unknown")
    first = None
    status = "unknown"
    if observations is not None:
        try:
            rows = iter(observations)
        except TypeError:
            invalid("observations", "ranked rows or None")
        if isinstance(observations, (str, bytes, Mapping)):
            invalid("observations", "a sequence of ranked rows")
        for rank, row in enumerate(rows, 1):
            if (
                not isinstance(row, Mapping)
                or integer(row.get("rank"), "observations", 1) != rank
            ):
                invalid("observations", "consecutive candidate ranks from one")
            distance = scalar(row.get("distance_angstrom"), "observations")
            overlap = scalar(row.get("lining_jaccard"), "observations")
            if distance < 0 or not 0 <= overlap <= 1:
                invalid(
                    "observations",
                    "a nonnegative distance and a Jaccard index between zero and one",
                )
            if (
                first is None
                and rank <= top_k
                and distance <= threshold
                and overlap >= minimum
            ):
                first = rank
        status = "miss" if first is None else "hit"
    margin = (
        None
        if center_margin is None
        else float(puw.get_value(center_margin, to_unit="angstrom"))
    )
    return dict(
        localization=status,
        first_rank=first,
        center_margin_angstrom=margin,
        probe_fits_center=None if margin is None else margin >= 0,
        access_state=access_state,
        top_k=top_k,
        distance_tolerance_angstrom=threshold,
        min_lining_jaccard=minimum,
    )
