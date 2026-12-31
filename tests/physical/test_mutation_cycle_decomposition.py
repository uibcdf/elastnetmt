"""Independent scalar responses, operator predictions and matched cycle axes."""

import json

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

STATES = ("reference", "single_a", "single_b", "double")
TERMS = ("raw_contribution", "relaxation_contribution", "inversion_contribution")


def _system(points):
    xyz = enm.pyunitwizard.quantity(np.array(points, dtype=float)[None], "nm")
    return msm.convert(xyz, to_form="molsysmt.MolSys")


def _weighted(source, weights):
    def spring(distances, pairs):
        return weights[tuple(pairs.T)]

    return enm.GaussianNetworkModel(
        source, selection="all", pbc=False, cutoff="all", spring=spring
    )


def _triangle(*conditions):
    # A direct spring k in parallel with two series springs x and y.
    source = _system([[0, 0, 0], [1, 0, 0], [0.5, 0.7, 0]])
    models = [
        _weighted(source, np.array([[0, k, x], [k, 0, y], [x, y, 0]], float))
        for k, x, y in conditions
    ]
    return enm.compare_partner_mutation_cycle(*models, receptor=[0, 1], partner=[2])


@pytest.mark.parametrize(
    "conditions,expected",
    [
        ([(1, 1, 1)] * 3 + [(2, 1, 1)], [7 / 30, 0, 0]),
        ([(1, 1, 1), (1, 1.5, 0.75), (1, 0.75, 1.5), (1, 1.25, 1.25)], [0, -2 / 39, 0]),
        ([(k, 1, 1) for k in range(1, 5)], [0, 0, -269 / 1260]),
        ([(1, 1, 1)] * 4, [0, 0, 0]),
    ],
)
def test_one_source_at_a_time(conditions, expected):
    cycle = _triangle(*conditions)
    result = enm.decompose_mutation_cycle(cycle)
    (row,) = result.rows()
    for term, value in zip(TERMS, expected, strict=True):
        assert row[term] == pytest.approx(value, abs=1e-12)
        assert getattr(result, term)[0, 1] == pytest.approx(value, abs=1e-12)
    assert row["stiffness_contribution"] == pytest.approx(sum(expected[:2]), abs=1e-12)
    assert row["effect_cycle"] == pytest.approx(sum(expected), abs=1e-12)
    for context, full in ((result.without_partner, False), (result.with_partner, True)):
        assert context.spring_status == context.operator_status == "available"
        for name, (k, x, y) in zip(STATES, conditions, strict=True):
            effective = k + (x * y / (x + y) if full else 0)
            np.testing.assert_allclose(
                context.operators[name],
                effective * np.array([[1, -1], [-1, 1]]),
                atol=1e-12,
            )
            assert context.measurements[name][0, 1] == pytest.approx(1 / effective)
        np.testing.assert_allclose(
            context.observed_cycle, sum(getattr(context, t) for t in TERMS), atol=1e-12
        )
        np.testing.assert_allclose(
            context.operators["double"] - context.additive_operator,
            context.operator_cycle,
        )
    swapped = enm.decompose_mutation_cycle(
        _triangle(conditions[0], conditions[2], conditions[1], conditions[3])
    )
    for name in TERMS:
        np.testing.assert_allclose(
            getattr(swapped, name), getattr(result, name), atol=1e-12
        )


def test_all_terms_nonzero_and_direct_rational_predictions():
    # k, x, y are independently varied. Predictions for the double:
    # raw = (4,2,2), effective = (2+2/3)+(3+2/3)-(1+1/2).
    cycle = _triangle((1, 1, 1), (2, 2, 1), (3, 1, 2), (5, 3, 4))
    result = enm.decompose_mutation_cycle(cycle)
    b, c = result.without_partner, result.with_partner
    assert b.spring_prediction[0, 1] == pytest.approx(1 / 4)
    assert c.spring_prediction[0, 1] == pytest.approx(1 / 5)
    assert c.operator_prediction[0, 1] == pytest.approx(6 / 29)
    assert c.relaxed_additive_operator[0, 0] == pytest.approx(5)
    assert c.additive_operator[0, 0] == pytest.approx(29 / 6)
    assert c.operator_cycle[0, 0] == pytest.approx(5 + 12 / 7 - 29 / 6)
    assert c.raw_contribution[0, 1] == pytest.approx(7 / 47 - 1 / 5)
    assert c.relaxation_contribution[0, 1] == pytest.approx(1 / 5 - 6 / 29)
    assert c.inversion_contribution[0, 1] == pytest.approx(
        6 / 29 - 3 / 8 - 3 / 11 + 2 / 3
    )
    assert all(abs(getattr(result, name)[0, 1]) > 1e-4 for name in TERMS)
    np.testing.assert_allclose(
        sum(getattr(result, name) for name in TERMS), cycle.effect_cycle, atol=1e-12
    )


def test_negative_spring_only_withholds_raw_terms(tmp_path):
    cycle = _triangle((1, 1, 1), (1, 0.25, 1), (1, 0.25, 1), (1, 0.75, 1))
    result = enm.decompose_mutation_cycle(cycle)
    full = result.with_partner
    assert full.spring_status == "negative_spring"
    assert full.relaxed_additive_operator is None
    assert full.operator_prediction[0, 1] == pytest.approx(1 / 0.9)
    assert result.raw_contribution is result.relaxation_contribution is None
    np.testing.assert_allclose(
        result.stiffness_contribution + result.inversion_contribution,
        cycle.effect_cycle,
        atol=1e-12,
    )
    path = tmp_path / "missing.npz"
    result.save(path)
    assert list(enm.load_result(path).rows()) == list(result.rows())


def test_detached_environment_fails_before_relaxation():
    # The additive prediction disconnects only the partner. Simply reducing
    # this invalid prediction would give a misleading connected receptor.
    cycle = _triangle((1, 2, 2), (1, 1, 1), (1, 1, 1), (1, 2, 1))
    result = enm.decompose_mutation_cycle(cycle)
    assert result.with_partner.spring_status == "extra_zero_modes"
    assert result.with_partner.operator_status == "available"
    assert result.without_partner.spring_status == "available"
    assert result.raw_contribution is None
    assert result.inversion_contribution is not None


@pytest.mark.parametrize(
    "k0,expected", [(2, "extra_zero_modes"), (4, "invalid_spectrum")]
)
def test_invalid_effective_prediction_keeps_observed_terms(k0, expected):
    cycle = _triangle((k0, 1, 1), (1, 1, 1), (1, 1, 1), (2, 2, 1))
    result = enm.decompose_mutation_cycle(cycle)
    assert result.without_partner.operator_status == expected
    assert result.without_partner.operator_prediction is None
    assert result.inversion_contribution is result.stiffness_contribution is None
    np.testing.assert_array_equal(result.effect_cycle, cycle.effect_cycle)
    assert next(result.rows())["effect_cycle"] is not None


def test_valid_raw_prediction_with_indefinite_effective_sum():
    result = enm.decompose_mutation_cycle(
        _triangle((0.1, 2, 2), (0.1, 0.1, 2), (0.1, 2, 0.1), (0.1, 1, 1))
    )
    assert result.with_partner.operator_status == "invalid_spectrum"
    assert result.with_partner.spring_status == "available"
    assert result.raw_contribution is not None
    assert result.relaxation_contribution is result.inversion_contribution is None


def _permuted(missing=(), nodes=None):
    # Four receptor atoms, two partner atoms and one mobile background atom.
    weights = np.array(
        [
            [0, 3, 0, 0, 5, 1, 0],
            [3, 0, 2, 1, 0, 0, 1],
            [0, 2, 0, 3, 0, 0, 2],
            [0, 1, 3, 0, 1, 0, 0],
            [5, 0, 0, 1, 0, 2, 0],
            [1, 0, 0, 0, 2, 0, 1],
            [0, 1, 2, 0, 0, 1, 0],
        ],
        float,
    )
    models, maps, receptor, partner = {}, {}, {}, {}
    for i, name in enumerate(STATES):
        perm = np.roll(np.arange(7), 2 * i)
        native = weights.copy()
        native[1, 2] = native[2, 1] = 2 + i
        native[0, 4] = native[4, 0] = 5 + i % 2
        native[4, 5] = native[5, 4] = 2 + i // 2
        other = np.zeros_like(weights)
        other[np.ix_(perm, perm)] = native
        source = _system([[j, 0, 0] for j in range(7)])
        models[name] = _weighted(source, other)
        receptor[name] = perm[[3, 0, 2, 1]]
        partner[name] = perm[[5, 4]]
        if name != "reference":
            maps[name] = {
                j: int(v)
                for j, v in enumerate(perm)
                if not (name == "single_b" and j in missing)
            }
    return enm.compare_partner_mutation_cycle(
        **models, atom_maps=maps, receptor=receptor, partner=partner, nodes=nodes
    )


def test_common_retained_axis_is_independent_of_reporters_and_native_order():
    cycle = _permuted()
    result = enm.decompose_mutation_cycle(cycle)
    smaller = enm.decompose_mutation_cycle(_permuted(nodes=[1, 3]))
    for context in ("without_partner", "with_partner"):
        row = getattr(result, context)
        short = getattr(smaller, context)
        assert row.spring_status == row.operator_status == "available"
        ops = {}
        for k, name in enumerate(STATES):
            perm = np.roll(np.arange(7), 2 * k)
            np.testing.assert_array_equal(row.retained_atoms[name], perm[[3, 0, 2, 1]])
            extra = [6] if context == "without_partner" else [4, 5, 6]
            np.testing.assert_array_equal(row.eliminated_atoms[name], perm[extra])
            np.testing.assert_allclose(
                row.operators[name], short.operators[name], atol=1e-12
            )
            # Direct, independent Kirchhoff assembly in original atom order.
            pair = cycle.single_a if name == "reference" else getattr(cycle, name)
            graph = getattr(pair, context)
            prefix = "reference" if name == "reference" else "variant"
            axis = np.r_[row.retained_atoms[name], row.eliminated_atoms[name]]
            w = np.zeros((7, 7))
            ii, jj = getattr(graph, prefix + "_edges").T
            w[ii, jj] = w[jj, ii] = getattr(graph, prefix + "_weights")
            ops[name] = (np.diag(w.sum(axis=1)) - w)[np.ix_(axis, axis)]

        def schur(h):
            return h[:4, :4] - h[:4, 4:] @ np.linalg.solve(h[4:, 4:], h[4:, :4])

        for name, h in ops.items():
            np.testing.assert_allclose(row.operators[name], schur(h), atol=1e-12)
        h = ops["single_a"] + ops["single_b"] - ops["reference"]
        np.testing.assert_allclose(row.relaxed_additive_operator, schur(h), atol=1e-12)
        np.testing.assert_allclose(
            row.operator_cycle,
            schur(ops["double"])
            - schur(ops["single_a"])
            - schur(ops["single_b"])
            + schur(ops["reference"]),
            atol=1e-12,
        )
    for key in TERMS:
        assert getattr(smaller, key)[0, 1] == pytest.approx(
            getattr(result, key)[3, 0], abs=1e-12
        )


@pytest.mark.parametrize("missing", [(2,), (4,), (6,)])
def test_partial_maps_keep_all_native_nodes_and_resolvable_terms(missing, tmp_path):
    full = enm.decompose_mutation_cycle(_permuted())
    result = enm.decompose_mutation_cycle(_permuted(missing=missing))
    b, c = result.without_partner, result.with_partner
    assert c.spring_status == "incomplete_map"
    assert b.spring_status == ("available" if missing == (4,) else "incomplete_map")
    assert c.operator_status == b.operator_status == "available"
    assert result.raw_contribution is result.relaxation_contribution is None
    np.testing.assert_allclose(
        result.inversion_contribution + result.stiffness_contribution,
        result.effect_cycle,
        equal_nan=True,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        c.measurements["reference"],
        full.with_partner.measurements["reference"],
        atol=1e-12,
    )
    if missing == (2,):
        np.testing.assert_array_equal(c.retained_atoms["reference"], [3, 0, 1])
        np.testing.assert_array_equal(c.eliminated_atoms["reference"], [2, 4, 5, 6])
        assert np.isnan(result.inversion_contribution[2]).all()
        assert list(result.rows())[1]["inversion_contribution"] is None
        assert np.isfinite(result.cycle.double.delta[2]).all()
    for name in STATES:
        assert len(c.retained_atoms[name]) + len(c.eliminated_atoms[name]) == 7
    path = tmp_path / "gap.npz"
    result.save(path)
    restored = enm.load_result(path)
    assert list(restored.rows()) == list(result.rows())
    assert restored.with_partner.spring_status == "incomplete_map"


def test_archive_input_output_and_execution_credits(tmp_path, monkeypatch):
    import ackredit

    from elastnetmt import _rust

    cycle = _permuted()
    source = tmp_path / "source.npz"
    cycle.save(source)
    with ackredit.capture("predictions") as cap, enm.attribution():
        result = enm.decompose_mutation_cycle(source)
    assert isinstance(result, enm.MutationCycleDecomposition)
    assert isinstance(result.with_partner, enm.CycleStiffness)
    assert {i["id"] for i in cap.attribution.to_dict()["items"]} == {
        "doi:10.1016/S1359-0278(97)00024-2",
        "doi:10.1063/1.3013558",
    }
    assert {item["used_by"] for item in cap.attribution.to_dict()["uses"]} == {
        "decompose_mutation_cycle"
    }
    assert result.cycle.attribution == cycle.attribution
    path = tmp_path / "result.npz"
    result.save(path)
    with pytest.raises(FileExistsError):
        result.save(path)

    def denied(*args, **kwargs):
        raise AssertionError("numeric backend called while reopening results")

    for method in ("edge_operator", "relax", "eigh", "covariance_traces"):
        monkeypatch.setattr(_rust, method, denied)
    with ackredit.capture("reader") as reader, enm.attribution():
        restored = enm.load_result(path)
    assert not reader.attribution.to_dict()["uses"]
    assert restored.attribution == result.attribution
    assert list(restored.rows()) == list(result.rows())
    np.testing.assert_array_equal(
        restored.with_partner.relaxed_additive_operator,
        result.with_partner.relaxed_additive_operator,
    )
    np.testing.assert_array_equal(
        restored.with_partner.eliminated_atoms["double"],
        result.with_partner.eliminated_atoms["double"],
    )
    assert list(restored.cycle.spring_rows()) == list(cycle.spring_rows())


def test_archive_rejects_changed_axes_graphs_and_predictions(tmp_path):
    result = enm.decompose_mutation_cycle(_permuted())
    path = tmp_path / "test.npz"
    result.save(path)
    with np.load(path, allow_pickle=False) as archive:
        fields = dict(archive)
    for key in (
        "with_partner_operator_prediction",
        "without_partner_single_a",
        "cycle_reference_receptor_atoms",
        "cycle_with_partner_reference_weights",
    ):
        value = fields[key].copy()
        value.flat[0] += 1
        np.savez(tmp_path / "bad.npz", **(fields | {key: value}))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(tmp_path / "bad.npz")
    meta = json.loads(fields["metadata"].item())
    meta["with_partner"]["spring_status"] = "incomplete_map"
    np.savez(tmp_path / "bad.npz", **(fields | {"metadata": json.dumps(meta)}))
    with pytest.raises(enm.ArgumentError):
        enm.load_result(tmp_path / "bad.npz")
    result.with_partner.eliminated_atoms["double"][0] = -1
    with pytest.raises(enm.ArgumentError):
        result.save(tmp_path / "invalid.npz")
    assert not (tmp_path / "invalid.npz").exists()


def test_spring_table_exposes_unclipped_predictions_alongside_native_weights():
    cycle = _triangle((1, 1, 1), (1, 0.25, 1), (1, 0.25, 1), (1, 0.75, 1))
    edges = {row["pairs"]["reference"]: row for row in cycle.spring_rows()}
    assert edges[0, 2]["additive_weight"] == -0.5
    assert edges[0, 2]["weights"]["double"] == 0.75
    assert edges[0, 2]["weight_cycle"] == 1.25
    assert edges[0, 1]["additive_weight"] == 1
    assert (
        enm.decompose_mutation_cycle(cycle).with_partner.spring_status
        == "negative_spring"
    )


def test_signed_effective_coupling_can_be_stable_without_physical_raw_springs():
    # The two unit springs through node 2 supply a parallel stiffness of 1/2.
    # The pendant node 3 follows node 2 and adds no internal constraint.
    source = _system([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 2, 0]])
    models = [
        _weighted(
            source,
            np.array([[0, k, 1, 0], [k, 0, 1, 0], [1, 1, 0, 1], [0, 0, 1, 0]], float),
        )
        for k in (1, 3 / 8, 3 / 8, 1 / 2)
    ]
    cycle = enm.compare_partner_mutation_cycle(*models, receptor=[0, 1, 2], partner=[3])
    result = enm.decompose_mutation_cycle(cycle)
    for context in (result.without_partner, result.with_partner):
        assert context.additive_operator[0, 1] == pytest.approx(0.25)
        assert context.spring_status == "negative_spring"
        assert context.operator_status == "available"
        assert context.operator_prediction[0, 1] == pytest.approx(1 / (0.5 - 0.25))
        assert context.raw_contribution is context.relaxation_contribution is None
    np.testing.assert_allclose(result.effect_cycle, 0, atol=1e-12)


def test_reject_partial_modes_cartesian_and_tiny_budget_before_assembly(monkeypatch):
    from elastnetmt import _rust

    source = _system([[0, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 0], [1, 1, 1]])
    anm = enm.AnisotropicNetworkModel(source, selection="all", pbc=False, cutoff="all")
    cartesian = enm.compare_partner_mutation_cycle(
        *([anm] * 4), receptor=[0, 1, 2, 3], partner=[4]
    )
    gnm = _weighted(
        source,
        np.array(
            [
                [0, 1, 2, 0, 3],
                [1, 0, 0, 2, 2],
                [2, 0, 0, 3, 2],
                [0, 2, 3, 0, 1],
                [3, 2, 2, 1, 0],
            ]
        ),
    )
    partial = enm.compare_partner_mutation_cycle(
        *([gnm] * 4), receptor=[0, 1, 2, 3], partner=[4], n_modes=1
    )
    valid = _permuted()

    def denied(*args, **kwargs):
        raise AssertionError("attempted to assemble an unsupported cycle")

    monkeypatch.setattr(_rust, "edge_operator", denied)
    for unsupported in [None, 3, valid.double, cartesian, partial]:
        with pytest.raises(enm.ArgumentError, match="cycle"):
            enm.decompose_mutation_cycle(unsupported)
    for invalid in [False, -1, 0, 1e-7, np.nan]:
        with pytest.raises(enm.ArgumentError, match="dense_memory_mib"):
            enm.decompose_mutation_cycle(valid, dense_memory_mib=invalid)


def test_failed_native_validation_leaves_no_credit():
    import ackredit

    cycle = _permuted()
    actual = cycle.double.with_partner.variant_relative_fluctuations
    actual[0, 1] = actual[1, 0] = 10.0
    with ackredit.capture("failed") as reader, enm.attribution():
        with pytest.raises(enm.InvalidSpectrumError) as failure:
            enm.decompose_mutation_cycle(cycle)
    assert not reader.attribution.to_dict()["uses"]
    assert "with_partner" in " ".join(failure.value.__notes__)
    assert "double" in " ".join(failure.value.__notes__)


def test_optional_attribution_preserves_results(monkeypatch):
    from elastnetmt import _ackredit

    cycle = _triangle(*[(k, 1, 1) for k in range(1, 5)])
    monkeypatch.setattr(_ackredit, "is_installed", lambda name: False)
    with enm.attribution():
        result = enm.decompose_mutation_cycle(cycle)
    assert "ackredit" not in result.attribution
    assert len(result.attribution["references"]) == 2
    assert result.inversion_contribution[0, 1] == pytest.approx(-269 / 1260)
