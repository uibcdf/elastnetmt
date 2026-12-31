"""Offline checks of the current amide preparation on small PDB inputs."""

import hashlib
import json

import molsysmt as msm
import numpy as np
import pytest

from devtools import amide_structure_check as check
from devtools import amide_structures as inputs
from elastnetmt import pyunitwizard as puw


def structure(path, *, flip=False, gap=False):
    lines = []

    def atom(name, residue, chain, position, xyz):
        record = "ATOM" if chain == "A" else "HETATM"
        coords = "".join(f"{x:8.3f}" for x in xyz)
        lines.append(
            f"{record:<6}{len(lines) + 1:5d} {name:^4} {residue} {chain}{position:4d}    "
            f"{coords}{1:6.2f}{20:6.2f}          {name[0]:>2}\n"
        )

    # The first crystal residue is missing. Sequence positions include an
    # additional two-residue experimental prefix, as in the HBP test case.
    for i, name in enumerate(("GLY", "ALA", "PRO", "GLY")):
        x = i * 3.6 + (3.0 if gap and i >= 2 else 0.0)
        atom("N", name, "A", i + 2, (x, 0, 0))
        atom("CA", name, "A", i + 2, (x + 1.2, (-1) ** i * 0.9, 0.4 * i))
        atom("C", name, "A", i + 2, (x + 2.3, 0.2, 0.8))
    for group in (1, 2):
        # Repeated names between groups, reversed atom order within groups.
        for j in (1, 0) if flip else (0, 1):
            atom(("C1", "O1")[j], "LIG", "B", group, (3.3 * group + j, 2.1, 0.0))
    path.write_text("".join(lines) + "END\n")
    return path


def prepare(path):
    return inputs.prepare(
        path, chain="A", sequence="XXMGAPG", offset=2, first=2, ligand=("B", "LIG", 4)
    )


def test_preparation_maps_sequence_contacts_and_ligand_names(tmp_path):
    first = prepare(structure(tmp_path / "a.pdb"))
    with puw.context(standard_units=["pm", "ps", "kJ/mol", "radians"]):
        second = prepare(structure(tmp_path / "b.pdb", flip=True))
        np.testing.assert_array_equal(
            inputs.ligand_pairs(first, second),
            [[12, 13], [13, 12], [14, 15], [15, 14]],
        )
        distances = inputs.compare_structures(first, second)
    assert first.mapping["positions"] == [5]
    assert first.mapping["site"] == second.mapping["site"] == [4, 5, 6, 7]
    np.testing.assert_allclose(first.derivatives, second.derivatives, atol=1e-13)
    assert distances == pytest.approx(dict(ca=0, ligand=0), abs=1e-10)


def test_preparation_retains_chain_break_rule(tmp_path):
    with pytest.raises(ValueError, match="Backbone break"):
        prepare(structure(tmp_path / "broken.pdb", gap=True))


def test_loaded_ensemble_uses_requested_structure_and_experimental_offset(tmp_path):
    path = structure(tmp_path / "segment.pdb")
    first = msm.convert(str(path), to_form="molsysmt.MolSys")
    moved = msm.structure.translate(
        first, translation=puw.quantity([2, 1, -3], "angstrom")
    )
    ensemble = msm.append_structures(first, moved, in_place=False)
    options = dict(chain="A", sequence="GAPG", first=2, offset=-1)
    a = inputs.prepare(ensemble, structure_index=0, **options)
    b = inputs.prepare(ensemble, structure_index=1, **options)
    assert a.mapping == b.mapping and a.mapping["positions"] == [2]
    np.testing.assert_allclose(b.xyz, a.xyz + [2, 1, -3])
    np.testing.assert_allclose(a.derivatives, b.derivatives, atol=1e-12)
    assert msm.get(ensemble, n_structures=True) == 2
    with pytest.raises(ValueError, match="Incompatible receptor"):
        inputs.prepare(first, **dict(options, offset=-2))


def test_archived_replay_and_detached_attribution():
    ackredit = pytest.importorskip("ackredit")
    path = check.RECORD.with_name("2026-12-27-molecular-reuse.json")
    replay = json.loads(path.read_text())
    assert replay["inputs"] == {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (check.repeat.PRED, check.repeat.RESULT, check.RECORD)
    }
    assert (replay["axes"], replay["fits"], replay["states"]) == (16, 7, 46)
    assert replay["tolerance"] == 1e-8
    assert replay["maximum_absolute_difference"] == dict(
        ca_rmsd_angstrom=0, ligand_rmsd_angstrom=0, angular=0, trace=0, order=0
    )
    attr = replay["attribution"]
    assert attr["context"] == replay["versions"]
    uses = attr["uses"]
    assert {
        u["context"]["pdb"] for u in uses if "experimental_structures" in u["roles"]
    } == set(check.repeat.SOURCES)
    assert "software:molsysmt:" + replay["versions"]["molsysmt"] in {
        u["item_id"] for u in uses
    }
    with ackredit.capture("reader") as reader:
        bibliography = inputs.ir.bibliography(replay)
        assert "10.1002/prot.20226" in bibliography
        assert "10.1016/S0006-3495(01)76033-X" in bibliography
    assert not reader.attribution.to_dict()["uses"]
