"""NH-R9. Signed mixtures, allocation invariants and independent label replay."""

import csv
import json
from itertools import product

import molsysmt as msm
import numpy as np
import pytest
from pyunitwizard.record import RecordError

from devtools import amide_direction as direction
from devtools import amide_direction_score as labels
from devtools import amide_free as free
from devtools import amide_linear as linear
from devtools import amide_mixture_score as score
from devtools import amide_mixture_time as run
from devtools import amide_mixtures as mix
from devtools import amide_order_data as data


def test_design_covers_all_signed_rows_once_at_each_amplitude():
    coeff = mix.coefficients().reshape(13, 5, 2, 3)
    np.testing.assert_array_equal(coeff[:, :, 0], -coeff[:, :, 1])
    directions = set(product((-1, 0, 1), repeat=3)) - {(0, 0, 0)}
    for a, level in enumerate([0.05, 0.1, 0.25, 0.5, 1.0]):
        rows = coeff[:, a].reshape(-1, 3)
        assert {tuple(x) for x in np.sign(rows)} == directions
        np.testing.assert_allclose(np.linalg.norm(rows, axis=1), level)
    np.testing.assert_array_equal(
        np.count_nonzero(coeff[:, 0, 0], axis=1), [1] * 3 + [2] * 6 + [3] * 4
    )


def test_batch_and_proposal_ties_with_an_exact_total():
    values = np.repeat(np.arange(100)[:, None], 83, axis=1)
    for policy in mix.ALLOCATIONS:
        flags = mix.flag_rows(values, policy)
        weights = score.probabilities(flags, policy)
        realized = run.draw(flags, policy, np.random.default_rng(29))
        assert realized.sum() == 415
        assert weights.sum() == pytest.approx(415)
        if policy == "batch":
            np.testing.assert_array_equal(realized, values >= 95)
        else:
            np.testing.assert_allclose(weights, 0.05)
            assert sorted(realized.sum(axis=1)) == [4] * 85 + [5] * 15
    with pytest.raises(ValueError, match="integral"):
        run.draw(flags[:1], "proposal", np.random.default_rng(29))
    with pytest.raises(ValueError, match="flag stream"):
        mix.decode("0" * 129 + "9", 1)


def test_actual_mixed_samples_against_single_modes_and_original_triplet_fit(tmp_path):
    rng = np.random.default_rng(281)
    xyz = rng.uniform(-3, 3, (10, 3)).round(3)
    path = tmp_path / "ca.pdb"
    path.write_text(
        "".join(
            f"ATOM  {i:5d}  CA  ALA A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  \n"
            for i, (x, y, z) in enumerate(xyz, 1)
        )
        + "TER\nEND\n"
    )
    with mix.puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        system = msm.convert(str(path), to_form="molsysmt.MolSys")
        samples, moves, _ = mix.proposals(system, 0, np.arange(10), xyz)
        # Reconstruct all mixtures from the three measured single-mode endpoints.
        np.testing.assert_allclose(
            moves,
            np.einsum("ij,jkl->ikl", mix.coefficients(), moves[[9, 19, 29]]),
            atol=1e-10,
        )
        triads = np.array([[0, 1, 2], [3, 4, 5], [6, 7, 8]])
        u = np.eye(3)
        exact, approx = linear.predict(xyz[triads], moves[30:, triads], u, [1])
        expected = direction.error(exact, approx)[0]
        for policy in run.POLICIES:
            gap, _, seconds, calls = run.evaluate(
                samples, xyz, triads, u, policy, (1, 2)
            )
            selected = np.isfinite(gap)
            assert (
                selected.sum() == dict(none=0, all=300, batch=15, proposal=15)[policy]
            )
            np.testing.assert_allclose(
                gap[selected], expected[selected], rtol=0, atol=1e-6
            )
            assert calls == selected.any(axis=0).sum()
            assert seconds[-1] >= sum(seconds[:-1]) - 1e-9


@pytest.fixture(scope="module")
def records():
    pred = run.read()
    fits, times = score.read()
    return pred, fits, times


@pytest.fixture(scope="module")
def report(records):
    return score.summarize(*records)


def test_clock_rejects_wrong_roles_and_impossible_work(records):
    pred, fits, times = records
    code = "2LZJ"
    i = 8
    entry = pred["panel"][code]["structures"][i]
    r = times["panel"][code][i]
    g = labels.degrees(f"mixtures.{code}.{i}", fits["panel"][code][i], "gap")
    flags = {
        k: mix.decode(v, g.shape[1])[30:] for k, v in entry["flags"]["vector"].items()
    }

    def check(change):
        return list(score.timing(code, i, dict(r, **change), flags, g >= 5))

    with pytest.raises(RecordError):
        check(dict(seconds=times["panel"][code][15]["seconds"]))
    with pytest.raises(ValueError, match="Timed decisions"):
        check(dict(inspected=[0] * 4))
    wrong = data.quantity(np.ones((4, 6)), "second", "mixtures.2LZJ.8.times")
    with pytest.raises(ValueError, match="elapsed times"):
        check(dict(seconds=wrong))


def test_frozen_inputs_and_detached_attribution(tmp_path, records):
    pred, fits, times = records
    bad = tmp_path / "truncated.gz"
    bad.write_bytes(mix.PRED.read_bytes()[:-1])
    with pytest.raises(ValueError, match="Changed NH-R9 input"):
        run.read(bad)
    with pytest.raises(ValueError, match="timing axes"):
        score.verify(pred, fits, dict(times, policies=times["policies"][::-1]))
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("offline NH-R9") as cap:
        bib = labels.bibliography(fits)
    assert not cap.attribution.to_dict()["uses"]
    assert bib.strip() == mix.BASE.with_suffix(".bib").read_text().strip()
    assert "10.1016/S0006-3495(01)76033-X" in bib
    assert "10.13018/BMR" not in bib
    assert all(ref["doi"] in bib for ref, _, _ in direction.credits())


def test_tables_reproduce_all_strata_and_equal_protein_means(report):
    table, clock, summary = report
    assert len(clock) == 440
    assert summary == json.loads(mix.BASE.with_suffix(".json").read_text())
    for rows, filename in (
        (table, mix.BASE.with_suffix(".csv")),
        (clock, mix.BASE.with_name(mix.BASE.name + "-clock.csv")),
    ):
        with filename.open(newline="") as source:
            assert list(csv.DictReader(source)) == [
                {k: str(v) if v is not None else "" for k, v in r.items()} for r in rows
            ]
    main = [
        r
        for r in table
        if r["structure_index"] == "all"
        and r["amplitude"] == "all"
        and r["sign"] == "both"
        and r["rule"] == "vector"
    ]
    pair = []
    for code in free.panel():

        def get(group, allocation):
            return next(
                r
                for r in main
                if r["code"] == code
                and r["allocation"] == allocation
                and r["group"] == group
            )

        for a in mix.ALLOCATIONS:
            whole = get("mixture", a)
            assert whole["inspection_fraction"] == pytest.approx(0.05)
            for key in ("opportunities", "events", "inspections", "misses"):
                assert whole[key] == pytest.approx(
                    get("pair", a)[key] + get("triple", a)[key]
                )
        if code in free.PRIMARY:
            pair.append(
                get("mixture", "batch")["recall"] - get("mixture", "proposal")["recall"]
            )
    assert summary["batch_minus_proposal"] == pytest.approx(np.mean(pair))
    assert summary["omit"]["2JUO"] == pytest.approx(np.mean(pair[1:]))
    assert sum(r["inspections"] for r in clock if r["policy"] == "all") == 1055000
    for policy in mix.ALLOCATIONS:
        assert sum(r["inspections"] for r in clock if r["policy"] == policy) == 52750


def test_expected_misses_from_raw_site_flags(records, report):
    # Recount each boundary without using the production probability or metrics helpers.
    pred, fits, _ = records
    table, _, _ = report
    for code, entry in pred["panel"].items():
        for policy in mix.ALLOCATIONS:
            total = 0
            for i, r in enumerate(entry["structures"]):
                gap = labels.degrees(
                    f"mixtures.{code}.{i}", fits["panel"][code][i], "gap"
                )
                flags = np.array(list(r["flags"]["vector"][policy]), int).reshape(
                    130, -1
                )[30:]
                batches = 1 if policy == "batch" else 100
                for d, g in zip(
                    flags.reshape(batches, -1), gap.reshape(batches, -1), strict=True
                ):
                    remaining = len(d) / 20 - np.count_nonzero(d == 2)
                    p = remaining / np.count_nonzero(d == 1)
                    total += np.count_nonzero((d == 0) & (g >= 5)) + (
                        1 - p
                    ) * np.count_nonzero((d == 1) & (g >= 5))
            row = next(
                x
                for x in table
                if x["code"] == code
                and x["structure_index"] == "all"
                and x["group"] == "mixture"
                and x["amplitude"] == "all"
                and x["sign"] == "both"
                and x["rule"] == "vector"
                and x["allocation"] == policy
            )
            assert row["misses"] == pytest.approx(total, abs=1e-9)


def test_primary_margin_uses_expected_counts_and_equal_protein_weights(report):
    table, clock, summary = report
    rows = [
        r
        for r in table
        if r["role"] == "primary"
        and r["structure_index"] == "all"
        and r["group"] == "mixture"
        and r["amplitude"] == "all"
        and r["sign"] == "both"
        and r["rule"] == "vector"
        and r["allocation"] == "proposal"
    ]
    expected = sum(r["misses"] for r in rows)
    observed = sum(
        r["misses"]
        for r in clock
        if r["code"] in free.PRIMARY and r["policy"] == "proposal"
    )
    assert sum(r["events"] for r in rows) == 5119
    assert expected == pytest.approx(229.55)
    assert observed == 233
    assert summary["means"]["mixture"]["vector_batch"]["recall"] == 1
    improvement = summary["batch_minus_proposal"]
    assert improvement == pytest.approx(
        sum(r["misses"] / r["events"] for r in rows) / 4
    )
    assert 0.0496 < improvement < 0.05
    assert min(summary["omit"].values()) < 0.05 < max(summary["omit"].values())
    assert all(r["recall"] is None for r in table if r["events"] == 0)
