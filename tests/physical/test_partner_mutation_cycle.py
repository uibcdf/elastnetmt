"""Mechanical mutation cycles over four complexes and four deletion controls."""

import json
from dataclasses import replace

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

GNM = enm.GaussianNetworkModel
ANM = enm.AnisotropicNetworkModel
STATES = ("reference", "single_a", "single_b", "double")


def _system(xyz):
    coords = enm.pyunitwizard.quantity(np.asarray(xyz, float)[None], "nm")
    return msm.convert(coords, to_form="molsysmt.MolSys")


def _bridge(k, tail=1.0):
    # In B the edges 0--1 and 1--2 have weights k and tail. In C
    # the free partner adds a path 0--3--1 equivalent to a spring of 1/2.
    source = _system([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0.5, 0.8, 0]])

    def spring(distances, pairs):
        return np.select(
            [(pairs == [0, 1]).all(axis=1), (pairs == [1, 2]).all(axis=1)],
            [k, tail],
            default=1.0,
        )

    return GNM(source, selection="all", pbc=False, cutoff="1.1 nm", spring=spring)


def _cycle(*models, **options):
    kwargs = dict(receptor=[2, 0, 1], partner=[3]) | options
    return enm.compare_partner_mutation_cycle(*models, **kwargs)


def test_additive_stiffness_and_nonadditive_response():
    models = [_bridge(k) for k in range(1, 5)]
    cycle = _cycle(*models)
    assert isinstance(cycle, enm.PartnerMutationCycle)
    assert cycle.alignment_atoms is None
    assert cycle.single_a.with_partner.changes == {(0, 1): 2}
    assert cycle.single_b.without_partner.changes == {(0, 1): 3}
    assert cycle.double.with_partner.changes == {(0, 1): 4}
    row = next(cycle.rows())
    assert row["pairs"] == dict.fromkeys(STATES, (2, 0))
    for k, name in enumerate(STATES, 1):
        b = 1.0 + 1.0 / k
        c = 1.0 + 1.0 / (k + 0.5)
        assert row["without_partner"][name] == pytest.approx(b)
        assert row["with_partner"][name] == pytest.approx(c)
        assert row["effects"][name] == pytest.approx(c - b)
        assert cycle.effects[name][0, 1] == pytest.approx(c - b)
    for field, expected in [
        ("without_partner_cycle", 5 / 12),
        ("with_partner_cycle", 64 / 315),
        ("effect_cycle", -269 / 1260),
    ]:
        assert row[field] == pytest.approx(expected)
        assert getattr(cycle, field)[0, 1] == pytest.approx(expected)
    np.testing.assert_allclose(
        cycle.effect_cycle,
        cycle.with_partner_cycle - cycle.without_partner_cycle,
        atol=1e-12,
    )
    swapped = _cycle(models[0], models[2], models[1], models[3])
    np.testing.assert_allclose(swapped.effect_cycle, cycle.effect_cycle, atol=1e-12)
    np.testing.assert_array_equal(swapped.paired_counts, [2, 2, 2])


def test_independent_series_changes_give_zero_cycles():
    # The two substitutions change separate series springs. Both alter
    # the terminal response but their effects add even with the partner.
    cycle = _cycle(_bridge(1), _bridge(2), _bridge(1, 3), _bridge(2, 3))
    assert abs(cycle.single_a.delta[0, 1]) > 0.1
    assert abs(cycle.single_b.with_partner.delta[0, 1]) > 0.5
    for values in (
        cycle.without_partner_cycle,
        cycle.with_partner_cycle,
        cycle.effect_cycle,
    ):
        np.testing.assert_allclose(values, 0, atol=1e-12)


def test_exactly_eight_solves_and_no_new_credits_on_read(tmp_path, monkeypatch):
    import ackredit

    models = [_bridge(k) for k in range(1, 5)]
    calls = []
    solve = GNM.solve_modes

    def counted(self, *args, **kwargs):
        calls.append(self.n_nodes)
        return solve(self, *args, **kwargs)

    monkeypatch.setattr(GNM, "solve_modes", counted)
    with ackredit.capture("calculation") as capture, enm.attribution():
        result = _cycle(*models, nodes=[0, 2])
    assert sorted(calls) == [3] * 4 + [4] * 4
    assert {item["used_by"] for item in capture.attribution.to_dict()["uses"]} == {
        "compare_partner_mutation_cycle"
    }
    ids = {item["id"] for item in result.attribution["references"]}
    assert "doi:10.1016/S1359-0278(97)00024-2" in ids
    assert not any("journal.pcbi.1000544" in key for key in ids)
    with ackredit.capture("reader") as reader, enm.attribution():
        path = tmp_path / "cycle.npz"
        result.save(path)
        with pytest.raises(FileExistsError):
            result.save(path)
        restored = enm.load_result(path)
    assert not reader.attribution.to_dict()["uses"]
    assert restored.attribution == result.attribution
    assert list(restored.rows()) == list(result.rows())
    np.testing.assert_array_equal(restored.effect_cycle, result.effect_cycle)
    assert (
        restored.single_a.with_partner.reference_weights
        is restored.double.with_partner.reference_weights
    )
    assert len(calls) == 8


def _permuted_panel(factory):
    # All eight graphs retain the background at 6. Different sites are
    # deliberately missing from each map, not from the native networks.
    xyz = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0.2, 1.1],
            [0.2, 1.1, 1],
            [1, 1, 0.1],
            [1.4, 1.2, 1.5],
            [1, 0.5, -0.8],
        ],
        float,
    )
    models, receptors, partners, maps = {}, {}, {}, {}
    for k, name in enumerate(STATES):
        perm = np.roll(np.arange(9), 2 * k)
        shifted = np.empty_like(xyz)
        shifted[perm] = xyz
        shifted[perm[7]] += [0, 0.1 * k, 0.05 * k]
        models[name] = factory(
            _system(shifted),
            selection="all",
            pbc=False,
            cutoff="all",
            spring=enm.InversePowerSpring(reference_distance="1 nm"),
        )
        receptors[name] = perm[[2, 0, 4, 1, 3, 5]]
        partners[name] = perm[[7, 8]]
        if k:
            maps[name] = {i: int(j) for i, j in enumerate(perm) if i != 2 + k}
    return dict(**models, receptor=receptors, partner=partners, atom_maps=maps)


@pytest.mark.parametrize("factory", [GNM, ANM])
def test_variant_specific_gaps_keep_individual_terms_and_common_fit(factory, tmp_path):
    args = _permuted_panel(factory)
    result = enm.compare_partner_mutation_cycle(**args)
    np.testing.assert_array_equal(result.reference_atoms, [2, 0, 4, 1, 3, 5])
    np.testing.assert_array_equal(result.paired_counts, [2, 2, 0, 2, 0, 0])
    assert result.atom_maps == args["atom_maps"]
    assert len(list(result.rows())) == 15
    assert np.isfinite(result.effect_cycle).sum() == 9
    assert np.isfinite(result.effects["reference"]).all()
    row = next(row for row in result.rows() if row["pairs"]["reference"] == (2, 4))
    assert row["pairs"]["single_b"] is None
    assert row["effects"]["single_b"] is None
    assert np.isfinite(row["effects"]["double"])
    assert (
        row["effect_cycle"]
        is row["with_partner_cycle"]
        is row["without_partner_cycle"]
        is None
    )
    assert np.isnan(result.effect_cycle[0, 2])
    assert not np.isnan(result.single_a.delta[0, 2])
    np.testing.assert_allclose(
        result.effect_cycle,
        result.with_partner_cycle - result.without_partner_cycle,
        atol=1e-12,
        equal_nan=True,
    )

    subset = enm.compare_partner_mutation_cycle(**args, nodes=[0, 2])
    assert subset.effect_cycle[0, 1] == pytest.approx(
        result.effect_cycle[0, 1], abs=1e-11
    )
    shared = [2, 0, 1]
    if factory is ANM:
        np.testing.assert_array_equal(result.alignment_atoms, shared)
        # Each separate reference/variant match has five fit candidates.
        # Only three sites are universal.
        for name in STATES[1:]:
            comparison = getattr(result, name)
            alignment = [args["atom_maps"][name][i] for i in shared]
            for child in (comparison.without_partner, comparison.with_partner):
                assert child.reference_metadata["alignment_atoms"] == shared
                assert child.variant_metadata["alignment_atoms"] == alignment
            independent = enm.compare_contact_changes(
                args["reference"],
                args[name],
                nodes=[0, 2],
                atom_map=args["atom_maps"][name],
                alignment_nodes=shared,
            )
            np.testing.assert_allclose(
                subset.with_partner[name],
                independent.variant_relative_fluctuations,
                atol=1e-11,
            )
        # A pairwise fit on a larger anchor set would silently change the observable.
        alone = enm.compare_partner_fluctuations(
            args["reference"],
            args["single_a"],
            args["receptor"]["reference"],
            args["partner"]["reference"],
            variant_receptor=args["receptor"]["single_a"],
            variant_partner=args["partner"]["single_a"],
            atom_map=args["atom_maps"]["single_a"],
        )
        assert (
            abs(alone.reference_effect[0, 1] - result.effects["reference"][0, 1]) > 1e-6
        )
    path = tmp_path / "panel.npz"
    result.save(path)
    loaded = enm.PartnerMutationCycle.load(path)
    assert list(loaded.rows()) == list(result.rows())
    assert loaded.atom_maps == result.atom_maps
    np.testing.assert_array_equal(loaded.effect_cycle, result.effect_cycle)
    # A standalone child archive also remembers the projection used here.
    result.double.save(tmp_path / "child.npz")
    np.testing.assert_array_equal(
        enm.load_result(tmp_path / "child.npz").delta, result.double.delta
    )


@pytest.mark.parametrize("budget", [0.001, 256])
def test_partial_spectra_with_background_and_distinct_indexing(budget):
    xyz = [[i, 0, 0] for i in range(11)]
    model = GNM(
        _system(xyz),
        selection="atom_index in [1,2,3,4,5,6,7,8,9]",
        cutoff="1.1 nm",
        pbc=False,
    )
    result = _cycle(
        model,
        model,
        model,
        model,
        receptor=[4, 3, 2, 6],
        partner=[8],
        nodes="atom_index in [3,5,9]",
        n_modes=2,
        dense_memory_mib=budget,
    )
    np.testing.assert_array_equal(result.reference_atoms, [5, 3])
    np.testing.assert_allclose(result.effect_cycle, 0, atol=1e-10)
    assert result.double.without_partner.n_modes == 2
    assert ("residuals" in result.single_b.with_partner.variant_metadata) == (
        budget < 1
    )


@pytest.mark.parametrize(
    "settings",
    [
        {"atom_maps": {0: 0, 1: 1}},
        {"atom_maps": {"single_a": None, "single_b": None}},
        {
            "atom_maps": {
                "single_a": None,
                "single_b": None,
                "double": {0: 3, 1: 1, 2: 2},
            }
        },
        {
            "atom_maps": {
                "single_a": {1: 1, 2: 2},
                "single_b": {0: 0, 2: 2},
                "double": None,
            }
        },
        {
            "atom_maps": {
                "single_a": None,
                "single_b": None,
                "double": {0: 0, 1: 0, 2: 2},
            }
        },
        {"nodes": [1, True]},
        {"nodes": [0, 3]},
        {"receptor": {"reference": [0, 1]}},
        {"receptor": dict.fromkeys(STATES, [0, True, 2])},
        {"partner": dict.fromkeys(STATES, [1])},
        {"partner": {"single_a": [3], "single_b": [3], "double": [3]}},
        {"n_modes": 0},
        {"dense_memory_mib": 0},
    ],
)
def test_invalid_panel(settings):
    model = _bridge(1)
    with pytest.raises(enm.ArgumentError):
        _cycle(model, model, model, model, **settings)


def test_failed_last_variant_emits_no_credits():
    import ackredit

    model = _bridge(1)
    with ackredit.capture("invalid") as cap, enm.attribution():
        with pytest.raises(enm.ArgumentError):
            _cycle(model, model, model, None)
        with pytest.raises(enm.ArgumentError, match="spring") as error:
            other = GNM(
                model.molecular_system,
                selection="all",
                cutoff="1.1 nm",
                pbc=False,
                spring=2.0,
            )
            _cycle(model, model, model, other)
        assert "double" in " ".join(error.value.__notes__)
        partner = dict.fromkeys(STATES, [3])
        partner["double"] = [1]
        # Removing the bridge center disconnects the final control.
        with pytest.raises(enm.DegenerateNetworkError) as error:
            _cycle(
                model,
                model,
                model,
                model,
                receptor=[0, 2],
                partner=partner,
                atom_maps=dict(single_a=None, single_b=None, double={0: 0, 2: 2}),
            )
        assert "without_partner" in " ".join(error.value.__notes__)
        assert "double" in " ".join(error.value.__notes__)
    assert not cap.attribution.to_dict()["uses"]


def test_each_anm_match_can_be_sufficient_while_the_common_fit_is_not():
    args = _permuted_panel(ANM)
    del args["atom_maps"]["double"][1]
    with pytest.raises(enm.ArgumentError, match="atom_maps"):
        enm.compare_partner_mutation_cycle(**args)


def test_reject_cross_panel_mix_and_damaged_archives(tmp_path):
    models = [_bridge(i) for i in range(1, 5)]
    result = _cycle(*models)
    path = tmp_path / "panel.npz"
    result.save(path)
    with np.load(path, allow_pickle=False) as archive:
        fields = dict(archive)
    assert sum(key.endswith("reference_relative_fluctuations") for key in fields) == 2
    other = _cycle(*reversed(models))
    with pytest.raises(enm.ArgumentError, match="reference"):
        replace(result, double=other.double).save(tmp_path / "mixed.npz")
    assert not (tmp_path / "mixed.npz").exists()

    def reject(**updates):
        np.savez(tmp_path / "bad.npz", **(fields | updates))
        with pytest.raises(enm.ArgumentError):
            enm.load_result(tmp_path / "bad.npz")

    reject(single_a_variant_partner_atoms=[2])
    reject(single_b_without_partner_variant_weights=np.array([1.0, 3.0]))
    reject(double_with_partner_variant_relative_fluctuations=np.zeros((2, 2)))
    for mutate in (
        lambda meta: meta.pop("single_a"),
        lambda meta: meta["attribution"].update(
            operation="compare_partner_fluctuations"
        ),
        lambda meta: meta["double"].update(schema="unknown"),
        lambda meta: meta["single_b"]["with_partner"]["reference"].update(
            solver="another"
        ),
    ):
        metadata = json.loads(fields["metadata"].item())
        mutate(metadata)
        reject(metadata=json.dumps(metadata))


def test_optional_ackredit_keeps_scientific_references(monkeypatch, network_pdb):
    from elastnetmt import _ackredit

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: False)
    model = GNM(
        network_pdb,
        cutoff="all",
        spring=enm.AtomicContactSpring(cutoff="6 angstrom"),
        pbc=False,
    )
    with enm.attribution():
        result = _cycle(
            model, model, model, model, receptor=[0, 1, 2, 3], partner=[5, 6]
        )
    assert "ackredit" not in result.attribution
    assert "doi:10.1088/1478-3975/ac50ba" in {
        ref["id"] for ref in result.attribution["references"]
    }
    np.testing.assert_allclose(result.effect_cycle, 0, atol=1e-12)


def test_spring_cycles_use_mapped_union_and_keep_unmatched_edges(tmp_path):
    source = _system([[0, 0, 0], [0, 1, 0], [1, 0, 0], [0, 0, 1]])

    def graph(extra):
        def spring(distances, pairs):
            return np.where((pairs == [0, 2]).all(axis=1), extra, 1.0)

        return GNM(source, selection="all", cutoff="all", pbc=False, spring=spring)

    models = [graph(k) for k in (0, 0, 0, 2)]
    result = _cycle(*models, nodes=[1, 2])
    table = {row["pairs"]["reference"]: row for row in result.spring_rows()}
    assert len(table) == 6
    assert table[0, 2]["weights"] == dict(reference=0, single_a=0, single_b=0, double=2)
    assert table[0, 2]["weight_cycle"] == 2.0
    assert table[0, 2]["retained"]
    assert not table[0, 3]["retained"]
    for row in result.spring_rows():
        if row["pairs"]["reference"] != (0, 2):
            assert row["weight_cycle"] == 0
    partial = _cycle(
        *models,
        nodes=[1, 2],
        atom_maps={"single_a": {1: 1, 2: 2, 3: 3}, "single_b": None, "double": None},
    )
    table = {row["pairs"]["reference"]: row for row in partial.spring_rows()}
    assert table[0, 2]["weights"]["single_a"] is None
    assert table[0, 2]["weight_cycle"] is None
    assert table[1, 2]["weight_cycle"] == 0
    assert partial.single_a.with_partner.summary()["unmapped_variant"] == 2
    path = tmp_path / "cycle.npz"
    partial.save(path)
    assert list(enm.load_result(path).spring_rows()) == list(partial.spring_rows())


def test_reordered_springs_keep_zero_cycles_on_relabelled_graph():
    args = _permuted_panel(GNM)
    # Variant-specific changes affect only edges incident to the moved node 7.
    result = enm.compare_partner_mutation_cycle(**args)
    rows = {row["pairs"]["reference"]: row for row in result.spring_rows()}
    for edge in ((0, 1), (0, 2), (1, 2), (0, 6), (6, 8)):
        assert rows[edge]["weight_cycle"] == pytest.approx(0.0, abs=1e-12)
    assert rows[0, 3]["weight_cycle"] is None
    assert abs(rows[0, 7]["weight_cycle"]) > 1e-7
    # Rolling nine positions by four takes 0 to 5 and 7 to 3.
    assert rows[0, 7]["pairs"]["single_b"] == (3, 5)
