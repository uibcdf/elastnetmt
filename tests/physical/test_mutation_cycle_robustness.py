"""Mapped mutation cycles with independent scalar responses and incomplete support."""

import json
from dataclasses import replace

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

summarize = enm.summarize_mutation_cycle_robustness
POSITIVE = [(1, 1, 1)] * 3 + [(2, 1, 1)]
NEGATIVE = [(k, 1, 1) for k in range(1, 5)]
INVALID = [(1, 1, 1), (1, 0.25, 1), (1, 0.25, 1), (1, 0.75, 1)]
TERMS = ("raw_contribution", "relaxation_contribution", "inversion_contribution")
STATES = ("reference", "single_a", "single_b", "double")


def _cycle(settings, *, perm=None, gap=None, nodes=None):
    # Pair 0--1 has stiffness k in B and k + xy/(x+y) in C.
    # Site 2 follows 1 via one unit spring, so R(1,2) never changes.
    perm = np.arange(5) if perm is None else np.asarray(perm)
    points = np.array([[[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0]]], float)
    system = msm.convert(
        enm.pyunitwizard.quantity(points, "nm"), to_form="molsysmt.MolSys"
    )

    def make(k, x, y):
        weights = np.zeros((5, 5))
        weights[0, 1] = k
        weights[1, 2] = weights[3, 4] = 1
        weights[0, 3:] = x / 2
        weights[1, 3:] = y / 2
        native = np.zeros_like(weights)
        native[np.ix_(perm, perm)] = weights + weights.T

        def law(distances, pairs):
            return native[tuple(pairs.T)]

        return enm.GaussianNetworkModel(
            system, selection="all", spring=law, pbc=False, cutoff="all"
        )

    maps = dict.fromkeys(STATES[1:])
    if gap is not None:
        maps["single_b"] = {int(i): int(i) for i in perm if i != perm[gap]}
    return enm.compare_partner_mutation_cycle(
        *(make(*s) for s in settings),
        receptor=sorted(perm[:3]),
        partner=perm[3:],
        atom_maps=maps,
        nodes=nodes,
    )


@pytest.fixture(scope="module")
def grid():
    return {
        label: enm.decompose_mutation_cycle(_cycle(values))
        for label, values in (
            ("positive", POSITIVE),
            ("negative", NEGATIVE),
            ("neutral", [(1, 1, 1)] * 4),
            ("invalid", INVALID),
        )
    }


def test_signed_ranges_match_independent_exact_responses(grid):
    result = summarize({"absent": None, **grid})
    assert result.reference_configuration == "positive"
    assert result.unavailable_configurations == ("absent",)
    assert result.inputs["absent"] is None
    stats = result.statistics(
        configurations=["negative", "neutral", "positive", "absent"]
    )
    assert isinstance(stats, enm.CycleStatistics)
    assert isinstance(result.with_partner, enm.CycleMeasurements)
    assert stats.configurations == ("negative", "neutral", "positive", "absent")
    np.testing.assert_array_equal(stats.pairs, [[0, 1], [0, 2], [1, 2]])
    np.testing.assert_allclose(
        stats.values[:, 0], [-269 / 1260, 0, 7 / 30, np.nan], atol=1e-12
    )
    np.testing.assert_array_equal(stats.positive, [1, 1, 0])
    np.testing.assert_array_equal(stats.negative, [1, 1, 0])
    np.testing.assert_array_equal(stats.zero, [1, 1, 3])
    np.testing.assert_array_equal(stats.observed, [3, 3, 3])
    np.testing.assert_array_equal(stats.changes_sign, [True, True, False])
    np.testing.assert_array_equal(stats.has_zero_and_nonzero, [True, True, False])
    neutral = result.statistics(configurations=["negative", "neutral"])
    assert not neutral.changes_sign.any()
    assert next(neutral.rows())["has_zero_and_nonzero"] is True
    np.testing.assert_allclose(stats.minimum, [-269 / 1260, -269 / 1260, 0], atol=1e-12)
    np.testing.assert_allclose(stats.maximum, [7 / 30, 7 / 30, 0], atol=1e-12)
    np.testing.assert_allclose(stats.median, 0, atol=1e-12)
    rows = list(stats.rows())
    assert rows[0]["missing"] == 1 and rows[0]["values"]["absent"] is None
    assert rows[0]["changes_sign"] is True and rows[2]["changes_sign"] is False
    json.dumps(rows, allow_nan=False)
    assert list(result.rows()) == list(result.statistics().rows())
    assert result.statistics(context="without_partner").values[2, 0] == pytest.approx(
        5 / 12
    )
    assert result.statistics(context="with_partner").values[2, 0] == pytest.approx(
        64 / 315
    )
    for i, source in enumerate(grid.values(), 1):
        np.testing.assert_array_equal(
            result.effect_cycle[i], source.effect_cycle[tuple(result.pairs.T)]
        )
        for context in ("without_partner", "with_partner"):
            panel = getattr(result, context)
            native = getattr(source, context)
            for name in STATES:
                np.testing.assert_array_equal(
                    panel.measurements[name][i],
                    native.measurements[name][tuple(result.pairs.T)],
                )
            for term in (
                *TERMS,
                "stiffness_contribution",
                "operator_prediction",
                "spring_prediction",
            ):
                expected = getattr(native, term)
                values = result.statistics(term, context=context).values[i]
                if expected is None:
                    assert np.isnan(values).all()
                else:
                    np.testing.assert_array_equal(
                        values, expected[tuple(result.pairs.T)]
                    )


def test_paired_support_requires_predictions_in_both_contexts(grid):
    result = summarize({"native": grid["positive"].cycle, "lost": None, **grid})
    assert result.inputs["native"]["with_partner"]["spring_status"] == "not_supplied"
    assert (
        result.inputs["invalid"]["with_partner"]["spring_status"] == "negative_spring"
    )
    assert result.inputs["invalid"]["without_partner"]["spring_status"] == "available"
    np.testing.assert_array_equal(result.statistics().observed, [5] * 3)
    np.testing.assert_array_equal(
        result.statistics("spring_prediction").observed, [3] * 3
    )
    np.testing.assert_array_equal(
        result.statistics("operator_prediction").observed, [4] * 3
    )
    np.testing.assert_array_equal(
        result.statistics("spring_prediction", context="without_partner").observed,
        [4] * 3,
    )
    for context in ("effect", "with_partner", "without_partner"):
        for mask, expected, terms in (
            ("stiffness", 4, ("stiffness_contribution", "inversion_contribution")),
            ("complete", 3, TERMS),
        ):
            total = result.statistics(context=context, support=mask)
            assert (total.observed == expected).all()
            parts = [result.statistics(t, context=context, support=mask) for t in terms]
            for part in parts:
                np.testing.assert_array_equal(
                    np.isnan(total.values), np.isnan(part.values)
                )
            np.testing.assert_allclose(
                total.values, sum(p.values for p in parts), atol=1e-12
            )
    assert np.isfinite(result.without_partner.spring_prediction[-1]).all()
    only = result.statistics(configurations=["lost", "native"], support="complete")
    assert (
        np.isnan(only.median).all()
        and np.isnan(only.minimum).all()
        and np.isnan(only.maximum).all()
    )
    assert next(only.rows())["changes_sign"] is None
    assert next(only.rows())["observed"] == 0


def test_failed_effective_prediction_preserves_a_valid_spring_contrast(grid):
    settings = [(0.1, 2, 2), (0.1, 0.1, 2), (0.1, 2, 0.1), (0.1, 1, 1)]
    partial = enm.decompose_mutation_cycle(_cycle(settings))
    result = summarize({"negative": grid["negative"], "partial": partial})
    assert (
        result.inputs["partial"]["with_partner"]["operator_status"]
        == "invalid_spectrum"
    )
    assert (result.statistics("raw_contribution").observed == 2).all()
    assert (result.statistics("operator_prediction").observed == 1).all()
    assert (
        result.statistics("operator_prediction", context="without_partner").observed
        == 2
    ).all()
    assert (
        result.statistics("raw_contribution", support="stiffness").observed == 1
    ).all()
    assert (result.statistics(support="complete").observed == 1).all()


def test_same_original_atom_indices_in_different_reporter_orders(grid):
    other = _cycle(NEGATIVE, nodes=[2, 0, 1])
    np.testing.assert_array_equal(other.reference_atoms, [2, 0, 1])
    result = summarize({"first": grid["negative"], "second": other})
    np.testing.assert_allclose(
        result.effect_cycle[1], result.effect_cycle[0], atol=1e-12
    )
    np.testing.assert_array_equal(result.mapped_atoms["reference"][1], [0, 1, 2])


def test_reindexed_reporters_and_partial_between_configuration_map(grid):
    shifted = enm.decompose_mutation_cycle(_cycle(NEGATIVE, perm=[4, 0, 2, 1, 3]))
    cases = {"first": grid["positive"], "other": shifted}
    with pytest.raises(enm.ArgumentError, match="atom_map"):
        summarize(cases)
    remap = {"other": {0: 4, 1: 0, 2: 2}}
    result = summarize(cases, atom_maps=remap, pairs=[(2, 1), (2, 0), (1, 0)])
    np.testing.assert_array_equal(result.pairs, [[2, 1], [2, 0], [1, 0]])
    for state in STATES:
        np.testing.assert_array_equal(
            result.mapped_atoms[state], [[0, 1, 2], [4, 0, 2]]
        )
    np.testing.assert_allclose(
        result.effect_cycle[1], [0, -269 / 1260, -269 / 1260], atol=1e-12
    )
    subset = summarize(cases, atom_maps={"other": {0: 4, 1: 0}})
    np.testing.assert_array_equal(subset.mapped_atoms["reference"][1], [4, 0, -1])
    np.testing.assert_array_equal(subset.statistics().observed, [2, 1, 1])
    assert list(subset.rows())[1]["changes_sign"] is None
    assert np.isnan(subset.with_partner.measurements["reference"][1, 1:]).all()


def test_gaps_inside_a_cycle_preserve_individual_measurements(grid):
    missing = enm.decompose_mutation_cycle(_cycle(POSITIVE, gap=2))
    result = summarize({"incomplete": missing, "full": grid["negative"]})
    np.testing.assert_array_equal(result.mapped_atoms["single_b"][0], [0, 1, -1])
    assert np.isnan(result.with_partner.measurements["single_b"][0, 1:]).all()
    assert np.isfinite(result.with_partner.measurements["double"][0]).all()
    np.testing.assert_array_equal(result.statistics().observed, [2, 1, 1])
    np.testing.assert_array_equal(
        result.statistics(support="stiffness").observed, [2, 1, 1]
    )
    np.testing.assert_array_equal(
        result.statistics(support="complete").observed, [1, 1, 1]
    )
    assert (
        result.inputs["incomplete"]["with_partner"]["spring_status"] == "incomplete_map"
    )


def test_mismatched_decomposition_is_rejected_before_projecting_pairs(grid):
    mixed = replace(grid["positive"], cycle=grid["negative"].cycle)
    with pytest.raises(enm.ArgumentError, match="matching native"):
        summarize({"bad": mixed}, pairs=[[1, 2]])


def test_zero_tolerance_only_changes_sign_counts(grid):
    cases = {key: grid[key] for key in ("positive", "negative")}
    a = summarize(cases, pairs=[[1, 0]], zero_tolerance=0).statistics()
    b = summarize(cases, pairs=[[1, 0]], zero_tolerance=a.maximum[0]).statistics()
    assert a.changes_sign[0] and not b.changes_sign[0]
    assert b.zero[0] == 2
    np.testing.assert_array_equal(a.values, b.values)
    assert b.minimum[0] < 0 < b.maximum[0]
    assert b.median[0] == pytest.approx((7 / 30 - 269 / 1260) / 2)


def test_reading_sources_and_summary_records_no_new_method_uses(
    grid, tmp_path, monkeypatch
):
    import ackredit

    from elastnetmt import _rust

    original, parts = tmp_path / "cycle.npz", tmp_path / "parts.npz"
    grid["positive"].cycle.save(original)
    grid["negative"].save(parts)

    def blocked(*args, **kwargs):
        raise AssertionError("unexpected solve")

    for name in ("edge_operator", "eigh", "relax", "covariance_traces"):
        monkeypatch.setattr(_rust, name, blocked)
    with ackredit.capture("existing calculations") as capture, enm.attribution():
        result = summarize(
            {
                "missing": None,
                "native": str(original),
                "resolved": parts,
                "invalid": grid["invalid"],
            }
        )
        path = tmp_path / "summary.npz"
        result.save(path)
        with pytest.raises(FileExistsError):
            result.save(path)
        reopened = enm.load_result(path)
    assert isinstance(reopened, enm.MutationCycleRobustness)
    assert capture.attribution.to_dict()["uses"] == []
    assert reopened.input_attribution["native"] == {
        "cycle": grid["positive"].cycle.attribution
    }
    assert (
        reopened.input_attribution["resolved"]["decomposition"]
        == grid["negative"].attribution
    )
    assert reopened.attribution == result.attribution
    assert reopened.inputs == result.inputs
    assert list(reopened.rows()) == list(result.rows())
    np.testing.assert_array_equal(
        reopened.with_partner.spring_prediction, result.with_partner.spring_prediction
    )
    np.testing.assert_array_equal(
        reopened.statistics(support="stiffness").observed, [2] * 3
    )
    with pytest.raises(enm.ArgumentError):
        summarize({"not_a_cycle": path})


def test_archive_rejects_changed_fields_and_invalid_shape_before_save(grid, tmp_path):
    result = summarize({"missing": None, **grid})
    path = tmp_path / "good.npz"
    bad = tmp_path / "bad.npz"
    result.save(path)
    with np.load(path, allow_pickle=False) as archive:
        fields = dict(archive)
    for name in (
        "single_a",
        "pairs",
        "without_partner_double",
        "with_partner_spring_prediction",
    ):
        damaged = fields[name].copy()
        damaged.flat[3] += 1
        np.savez(bad, **{**fields, name: damaged})
        with pytest.raises(enm.ArgumentError):
            enm.load_result(bad)
    for key, value in (
        ("unit", "nm"),
        ("zero_tolerance", 42),
        ("configurations", ["lost"]),
    ):
        metadata = json.loads(fields["metadata"].item())
        metadata[key] = value
        np.savez(bad, **{**fields, "metadata": json.dumps(metadata)})
        with pytest.raises(enm.ArgumentError):
            enm.load_result(bad)
    result.with_partner.operator_prediction[0, 0] = 0
    with pytest.raises(enm.ArgumentError, match="support"):
        result.save(tmp_path / "invalid.npz")
    assert not (tmp_path / "invalid.npz").exists()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"atom_maps": {"positive": {0: 0}}},
        {"atom_maps": {"unknown": {0: 0}}},
        {"atom_maps": {"invalid": {0: 0, 1: 0}}},
        {"atom_maps": {"invalid": {1: 4}}},
        {"pairs": []},
        {"pairs": [0, 1]},
        {"pairs": [[1, 1]]},
        {"pairs": [[0, 1], [1, 0]]},
        {"pairs": [[0, False]]},
        {"pairs": [[0, 4]]},
        {"zero_tolerance": -1},
        {"zero_tolerance": True},
        {"zero_tolerance": np.inf},
        {"dense_memory_mib": 1e-9},
    ],
)
def test_input_guards(grid, kwargs):
    with pytest.raises(enm.ArgumentError):
        summarize(grid, **kwargs)


def test_unknown_statistic_or_configuration_is_not_silently_omitted(grid):
    for cases in (
        [],
        {},
        {" ": grid["positive"]},
        {"none": None},
        {"other": grid["positive"].with_partner},
    ):
        with pytest.raises(enm.ArgumentError):
            summarize(cases)
    result = summarize(grid)
    for options in (
        {"term": "bad"},
        {"context": "bad"},
        {"support": "bad"},
        {"configurations": []},
        {"configurations": "positive"},
        {"configurations": ["neutral", "unknown"]},
        {"configurations": ["neutral", "neutral"]},
    ):
        with pytest.raises(enm.ArgumentError):
            result.statistics(**options)


def test_anm_has_observations_without_predictions_and_rejects_gnm_pooling(grid):
    xyz = np.array([[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]]], float)
    system = msm.convert(
        enm.pyunitwizard.quantity(xyz, "nm"), to_form="molsysmt.MolSys"
    )
    model = enm.AnisotropicNetworkModel(
        system, selection="all", cutoff="all", pbc=False
    )
    cycle = enm.compare_partner_mutation_cycle(
        *([model] * 4), receptor=[0, 1, 2, 3], partner=[4]
    )
    result = summarize({"cartesian": cycle})
    assert result.inputs["cartesian"]["alignment_atoms"] == [0, 1, 2, 3]
    assert (result.statistics().zero == 1).all()
    assert not result.statistics(support="stiffness").observed.any()
    with pytest.raises(enm.ArgumentError, match="model family"):
        summarize({"cartesian": cycle, "scalar": grid["positive"]})


def test_optional_ackredit_absence_preserves_method_history(grid, monkeypatch):
    from elastnetmt import _ackredit

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: False)
    with enm.attribution():
        result = summarize(grid)
    assert "ackredit" not in result.attribution
    assert (
        result.input_attribution["positive"]["decomposition"]["references"]
        == grid["positive"].attribution["references"]
    )
