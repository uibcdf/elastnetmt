"""A branched sample has a reference and four proposals."""

import numpy as np
import pytest

from elastnetmt import ArgumentError, compare_sampled_access, summarize_sampled_access

PARENTS = np.array([-1, 0, 0, 2, 1])
STATES = {0: "closed", 1: "open", 2: "closed", 3: "open", 4: "closed"}


def test_view_differences_use_paired_structure_indices_and_whole_cohort_bounds():
    missing = dict(STATES)
    del missing[2]
    pair = compare_sampled_access(
        iter(PARENTS), STATES, reversed(list(missing.items()))
    )
    assert pair["paired_coverage"] == 0.75 and pair["conditional_difference"] == 0
    assert pair["difference_bounds"] == [0, 0.25]
    assert pair["persistence"] == {"retained": 2, "lost": 0, "unresolved": 0}
    assert pair["pairs"][1] == dict(
        structure_index=2, parent=0, first="closed", second="unknown", change="unknown"
    )
    reverse = compare_sampled_access(PARENTS, missing, STATES)
    assert reverse["difference_bounds"] == [-0.25, 0]
    other = compare_sampled_access(
        PARENTS,
        STATES,
        {1: "closed", 2: "open", 4: "open"},
        other_unresolved_edges=[(1, 4)],
    )
    assert other["persistence"] == {"retained": 0, "lost": 1, "unresolved": 1}
    assert other["conditional_difference"] == pytest.approx(1 / 3)
    assert other["counts"]["gained"] == 2
    assert other["second"]["transitions"][-1]["event"] == "unknown"
    assert other["first"]["transitions"][-1]["event"] == "closure"


def test_no_paired_support_or_empty_cohort_and_duplicate_rows():
    empty = compare_sampled_access([-1], {}, {})
    assert (
        empty["difference_bounds"]
        is empty["conditional_difference"]
        is empty["paired_coverage"]
        is None
    )
    missing = compare_sampled_access(PARENTS, {}, {})
    assert missing["difference_bounds"] == [-1, 1]
    assert missing["conditional_difference"] is None
    with pytest.raises(ArgumentError):
        compare_sampled_access(PARENTS, STATES, [(1, "closed"), (1, "closed")])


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


def test_point_fit_and_access_are_independent_of_localization():
    from elastnetmt import evaluate_pocket_localization

    rows = [
        dict(rank=i, distance_angstrom=d, lining_jaccard=j)
        for i, (d, j) in enumerate(((1.0, 0.1), (7.0, 1.0), (6.0, 0.1), (5.0, 0.30)), 1)
    ]
    assert evaluate_pocket_localization(rows)["localization"] == "miss"
    hit = evaluate_pocket_localization(
        rows, top_k=4, distance_tolerance="0.5 nm", center_margin="-0.1 nm"
    )
    assert (hit["localization"], hit["first_rank"], hit["probe_fits_center"]) == (
        "hit",
        4,
        False,
    )
    assert hit["access_state"] == "unknown"
    assert hit["center_margin_angstrom"] == pytest.approx(-1)
    assert (
        evaluate_pocket_localization([], center_margin="0 nm")["probe_fits_center"]
        is True
    )
    unknown = evaluate_pocket_localization(None, access_state="closed")
    assert unknown["localization"] == "unknown" and unknown["probe_fits_center"] is None
    assert unknown["access_state"] == "closed"


def test_pocket_evidence_rejects_invalid_measurements():
    from elastnetmt import ArgumentError, evaluate_pocket_localization

    for rows in (
        {"rank": 1},
        [{}],
        [dict(rank=2, distance_angstrom=1, lining_jaccard=0)],
        [dict(rank=1, distance_angstrom=float("nan"), lining_jaccard=0.3)],
        [dict(rank=1, distance_angstrom=2, lining_jaccard=1.1)],
    ):
        with pytest.raises(ArgumentError):
            evaluate_pocket_localization(rows)
    for options in (
        dict(center_margin="1 ps"),
        dict(min_lining_jaccard=-0.3),
        dict(access_state="wet"),
        dict(top_k=0),
    ):
        with pytest.raises(ArgumentError):
            evaluate_pocket_localization([], **options)
