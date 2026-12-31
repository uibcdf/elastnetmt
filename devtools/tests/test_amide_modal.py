"""NH-R7. Signed mode amplitudes, static load, evidence and equal-protein replay."""

import csv
from copy import deepcopy

import numpy as np
import pytest
from pyunitwizard.record import RecordError

from devtools import amide_direction as direction
from devtools import amide_direction_score as prior
from devtools import amide_free as free
from devtools import amide_modal_score as score
from devtools import amide_modal_study as study


def test_window_keeps_chained_ties_and_rejects_unresolved_spectra():
    vals = [1, 1, 2, 2 + 1.5e-8, 2 + 3e-8, 3]
    np.testing.assert_array_equal(study.window(vals), [0, 0, 1, 1, 1])
    for bad in ([0, 1, 2], [1, 2], [1, 3, 2], [1, 2, np.nan], [1e-9, 1, 2]):
        with pytest.raises(ValueError, match="Unresolved"):
            study.window(bad)


def test_modal_load_against_hessian_and_sampled_coordinates(tmp_path):
    # Irregular fully connected synthetic network with no tied low modes.
    xyz = np.random.default_rng(297).uniform(-3, 3, (8, 3)).round(3)
    path = tmp_path / "nodes.pdb"
    path.write_text(
        "".join(
            f"ATOM  {i:5d}  CA  ALA A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  \n"
            for i, (x, y, z) in enumerate(xyz, 1)
        )
        + "TER\nEND\n"
    )
    with study.puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        model = study.ir.network(str(path), np.arange(len(xyz)), "anm12")
        values = model.get_eigenvalues()
        h = model.get_force_constant_matrix()
        for k in range(3):
            d = study.sample(model, xyz, k, values[0] / values[k])
            np.testing.assert_allclose(d[:, :, 0], -d[:, :, 1], atol=1e-10)
            positive = d[0, -1, 1].ravel()
            assert positive[np.abs(positive).argmax()] > 0
            loads = np.linalg.norm(d.reshape(2, 5, 2, -1) @ h, axis=-1) / np.sqrt(
                len(xyz)
            )
            for sign in range(2):
                np.testing.assert_allclose(
                    loads[0, :, sign], np.asarray(study.GRID) * values[k], atol=1e-10
                )
                np.testing.assert_allclose(
                    loads[1, :, sign], np.asarray(study.GRID) * values[0], atol=1e-10
                )
        triplets = np.array([[0, 1, 2], [4, 5, 6]])
        entry = study.measure(
            model, xyz, triplets, np.eye(3)[:2], {"lowest": values[0]}, "modal.test"
        )
        _, _, gap = score.arrays("modal.test", entry, len(xyz), 2, values[0])
        assert gap.shape == (3, 2, 5, 2, 2)
        assert np.any(abs(gap[..., 0, :] - gap[..., 1, :]) > 1e-5)


@pytest.fixture(scope="module")
def archive():
    return score.read()


def test_site_evidence_has_complete_axes_and_equal_protein_weights(archive):
    rows, primary = score.summarize(archive)
    assert len(rows) == 110 * 3 * 2 * 5
    assert len(primary) == 10
    with study.BASE.with_suffix(".csv").open(newline="") as source:
        assert list(csv.DictReader(source)) == [
            {k: str(v) for k, v in r.items()} for r in rows
        ]
    count = 0
    independent = []
    for code, protein in archive["panel"].items():
        per_structure = []
        for i, entry in enumerate(protein["structures"]):
            g = prior.degrees(f"modal.{code}.{i}", entry, "gap")
            count += g.size
            per_structure.append(g.mean(axis=(0, 3, 4)))
        if code in free.PRIMARY:
            independent.append(np.mean(per_structure, axis=0))
    assert count == 633000
    np.testing.assert_allclose(
        [r["gap"] for r in primary], np.mean(independent, axis=0).ravel()
    )
    assert {
        r["structure_index"] for r in rows if r["code"] == "2LZJ" and r["mode"] == 0
    } == set(range(20))
    for r in primary[:5]:
        assert r["rms"] == pytest.approx(r["amplitude"])
        assert r["terminal"] > r["internal"]


def test_records_reject_swaps_cut_blocks_and_broken_scaling(archive):
    entry = archive["panel"]["2LZJ"]["structures"][8]
    mapping = direction.mappings()["2LZJ"]
    label = "modal.2LZJ.8"

    def unpack(row):
        return score.arrays(
            label,
            row,
            len(mapping["ca"]),
            len(mapping["positions"]),
            entry["eigenvalues"][0],
        )

    with pytest.raises(RecordError):
        unpack(dict(entry, rms=entry["peak"]))
    with pytest.raises(ValueError, match="Incomplete"):
        unpack(dict(entry, eigenvalues=entry["eigenvalues"][:-1]))
    rms, peak, gap = unpack(entry)
    with pytest.raises(ValueError, match="peak"):
        unpack(
            dict(
                entry, peak=study.data.quantity(rms * 0.5, "angstrom", label + ".peak")
            )
        )
    wrong = gap.copy()
    wrong[0, 1] = 0
    with pytest.raises(AssertionError):
        unpack(dict(entry, **direction.archive_errors(label, dict(gap=wrong))))
    with study.puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        for observed, expected in zip(unpack(entry), (rms, peak, gap), strict=True):
            np.testing.assert_allclose(observed, expected, atol=1e-10)


def test_traversal_reproduces_the_internal_outlier_on_both_branches(archive):
    code = "2JUO"
    protein = archive["panel"][code]
    site = protein["positions"].index(71)
    entry = protein["structures"][9]
    gap = prior.degrees("modal.2JUO.9", entry, "gap")[2, 0, :, :, site]
    path = study.BASE.with_name(study.BASE.name + "-site.csv")
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    assert len(rows) == 11
    assert [int(r["sign"]) for r in rows] == [0] + [-1, 1] * 5
    np.testing.assert_allclose(
        [float(r["rms"]) for r in rows], np.r_[0, np.repeat(study.GRID, 2)], atol=1e-10
    )
    np.testing.assert_allclose(
        [float(r["gap"]) for r in rows[1:]], gap.ravel(), rtol=0, atol=direction.ATOL
    )
    assert gap[2, 1] == pytest.approx(50.02851, abs=5e-6)
    assert float(rows[6]["ca_angle"]) == pytest.approx(166.08, abs=0.005)
    assert float(rows[6]["axis_ratio"]) > 1e-8


def test_shared_inputs_and_sampling_credit_are_required(archive):
    with pytest.raises(ValueError, match="inputs or axes"):
        score.validate(dict(archive, signs=[1, -1]))
    altered = deepcopy(archive["attribution"])
    altered["uses"] = [u for u in altered["uses"] if u["used_by"] != "sample_modes"]
    with pytest.raises(ValueError, match="sampling attribution"):
        score.validate(dict(archive, attribution=altered))


def test_ackredit_bibliography_replay_is_detached(archive):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("offline NH-R7") as cap:
        refs = prior.bibliography(archive)
    assert not cap.attribution.to_dict()["uses"]
    assert refs.strip() == study.BASE.with_suffix(".bib").read_text().strip()
    assert "10.1016/S0006-3495(01)76033-X" in refs
    assert all(ref["doi"] in refs for ref, _, _ in direction.credits())
    assert "10.13018/BMR" not in refs
