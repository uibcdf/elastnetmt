"""A branched sample has a reference and four proposals."""

import numpy as np
import pytest

from elastnetmt import ArgumentError, summarize_sampled_access

PARENTS = np.array([-1, 0, 0, 2, 1])
STATES = {0: "closed", 1: "open", 2: "closed", 3: "open", 4: "closed"}


def test_parent_edges_and_unknown_endpoint_are_preserved():
    result = summarize_sampled_access(PARENTS, reversed(list(STATES.items())))
    assert result["counts"] == {"open": 2, "closed": 2, "unknown": 0}
    assert result["open_fraction_bounds"] == [0.5, 0.5]
    assert [row["event"] for row in result["transitions"]] == [
        "opening",
        "unchanged",
        "opening",
        "closure",
    ]
    missing = dict(STATES)
    del missing[2]
    failed = summarize_sampled_access(PARENTS, missing)
    assert failed == summarize_sampled_access(PARENTS, {**missing, 2: "unknown"})
    assert failed["counts"] == {"open": 2, "closed": 1, "unknown": 1}
    assert failed["coverage"] == 0.75
    assert failed["conditional_open_fraction"] == pytest.approx(2 / 3)
    assert failed["open_fraction_bounds"] == [0.5, 0.75]
    assert [row["event"] for row in failed["transitions"]] == [
        "opening",
        "unknown",
        "unknown",
        "closure",
    ]


def test_correspondence_can_fail_with_known_endpoints():
    result = summarize_sampled_access(PARENTS, STATES, unresolved_edges=[(1, 4)])
    assert result["coverage"] == 1
    assert result["transitions"][-1] == {
        "parent": 1,
        "structure_index": 4,
        "event": "unknown",
    }
    empty = summarize_sampled_access([-1], {0: "open"})
    assert empty["open_fraction_bounds"] is empty["coverage"] is None
    assert empty["transitions"] == []
    unknown = summarize_sampled_access(PARENTS, {})
    assert unknown["conditional_open_fraction"] is None
    assert unknown["open_fraction_bounds"] == [0, 1]


@pytest.mark.parametrize(
    "parents,observations,edges",
    [
        ([], {}, []),
        ([1, 0], {}, []),
        ([-1, 1], {}, []),
        ([-1, -1], {}, []),
        ([-1, False], {}, []),
        (PARENTS, [(3, "open"), (3, "open")], []),
        (PARENTS, [(1, "absent")], []),
        (PARENTS, {-1: "closed"}, []),
        (PARENTS, {5: "open"}, []),
        (PARENTS, {True: "open"}, []),
        (PARENTS, {1: None}, []),
        (PARENTS, STATES, [(1, 3)]),
        (PARENTS, STATES, [(2, 3), (2, 3)]),
        (PARENTS, STATES, [(0, 5)]),
    ],
)
def test_invalid_axes_or_double_counting_are_rejected(parents, observations, edges):
    with pytest.raises(ArgumentError):
        summarize_sampled_access(parents, observations, unresolved_edges=edges)
