"""NH-R5. Compare triplet transport to deposited N–H directions without S² data."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np
from molsysmt.native import Structures

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import amide_free as free
from . import amide_free_score as prior
from . import amide_order_data as data
from . import amide_orientation_study as previous
from . import amide_structures as inputs
from . import mbp_partner as mb

BASE = free.BASE.with_name("2026-12-27-amide-direction")
PROTOCOL = BASE.with_name(BASE.name + "-protocol.md")
ARCHIVE = BASE.with_suffix(".json")
ATOL = 1e-6


def rotations(system, nodes, count):
    """Map targets to structure zero with the public MolSysMT fits."""
    targets = list(range(1, count))
    fit = msm.structure.least_rmsd_fit(
        system,
        selection_fit=nodes.tolist(),
        structure_indices=targets,
        reference_structure_index=0,
        use_gpu=False,
        num_threads=1,
        return_report=True,
    )
    transforms = fit["report"]["transforms"]
    if [r["structure_index"] for r in transforms] != targets or any(
        r["reference_structure_index"] != 0 for r in transforms
    ):
        raise ValueError("Changed fit direction or structure order")
    return np.array([r["rotation"] for r in transforms])


def vectors(system, pairs):
    report = msm.structure.get_vectors(
        system,
        selection=pairs,
        pairs=True,
        pbc=False,
        num_threads=1,
        output_type="dictionary",
    )
    np.testing.assert_array_equal(report["atom_indices"], pairs[:, 0])
    np.testing.assert_array_equal(report["atom_indices_2"], pairs[:, 1])
    np.testing.assert_array_equal(
        report["structure_indices"], np.arange(len(report["directions"]))
    )
    if not np.isfinite(report["directions"]).all():
        raise ValueError("Undefined direction")
    np.testing.assert_allclose(
        np.linalg.norm(report["directions"], axis=-1), 1, atol=1e-7
    )
    return report


def error(predicted, target):
    """Directed angular residual in degrees, stable at 0 and 180 degrees."""
    return np.degrees(
        np.arctan2(
            np.linalg.norm(np.cross(predicted, target), axis=-1),
            (predicted * target).sum(axis=-1),
        )
    )


def compare(system, sites, directions, fits):
    """Retain structure × site errors. L and G both map target to start."""
    count = len(directions)
    u = directions[0]
    v = directions[1:]
    local = np.stack(
        [rotations(system, i + np.arange(-1, 2), count) for i in sites], axis=1
    )
    carried = np.einsum("tsji,sj->tsi", local, u)
    residual = error(u, np.einsum("tsij,tsj->tsi", local, v))
    errors = {"triplet": residual.tolist()}
    for name, nodes in fits.items():
        g = rotations(system, nodes, count)
        target = np.einsum("tij,tsj->tsi", g, v)
        predicted = np.einsum("tij,tsj->tsi", g, carried)
        np.testing.assert_allclose(
            error(predicted, target), residual, atol=ATOL, rtol=0
        )
        errors[name] = error(u, target).tolist()
    return errors


def controls():
    """Prescribe separate rotations of the three nodes and a unit probe."""
    reference = np.array([[0, 0, 0], [1, 1, 0], [0, 1, 1]], float)
    triad = np.array([[0, 1, 0], [0, 0, 0], [1, 0, 1]], float)
    direction = np.array([[0, 0, 0], [1, 0, 0]], float)

    def turn(degrees):
        theta = np.radians(degrees)
        c, s = np.cos(theta), np.sin(theta)
        return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])

    offsets = [(0, 0), (0, 0), (35, 35), (0, 55), (20, -15)]
    xyz = []
    for k, (nodes, probe) in enumerate(offsets):
        points = np.vstack(
            (reference, triad @ turn(nodes).T + 3, direction @ turn(probe).T + 3)
        )
        xyz.append(points @ turn(52 * k).T + [k, 2 * k, -k])
    system = Structures(coordinates=puw.quantity(np.array(xyz), "angstrom"))
    u = vectors(system, np.array([[6, 7]]))["directions"]
    errors = compare(system, [4], u, {"fixed": np.arange(3)})
    for name, expected in [("fixed", [0, 35, 55, 15]), ("triplet", [0, 0, 55, 35])]:
        np.testing.assert_allclose(np.ravel(errors[name]), expected, atol=ATOL, rtol=0)
    return errors


def archive_errors(code, errors):
    return {
        name: data.quantity(np.asarray(values), "degree", f"direction.{code}.{name}")
        for name, values in errors.items()
    }


def pair_hydrogens(groups, nitrogen, atoms, memberships):
    by_group = {}
    for atom, group in zip(atoms, memberships, strict=True):
        by_group.setdefault(group, []).append(atom)
    if any(len(by_group.get(g, [])) != 1 for g in groups):
        raise ValueError("Missing or ambiguous deposited amide H")
    return np.column_stack((nitrogen, [by_group[g][0] for g in groups]))


def protein(path, case, mapping):
    if mb.digest(path) != case["cif"]:
        raise ValueError("Changed coordinates " + path.name)
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    count = msm.get(system, n_structures=True)
    if count != case["n_structures"]:
        raise ValueError("Incomplete coordinate ensemble")
    rec = inputs.prepare(
        system,
        chain="A",
        sequence=case["sequence"][: case["end"]],
        offset=case["begin"] - case["first"],
        first=case["first"],
    )
    alternate = msm.get(system, element="atom", alternate_location=True) or []
    if rec.mapping != mapping or any(site["location_id"] for site in alternate if site):
        raise ValueError("Changed Cα axis or alternate site")

    def groups(atoms):
        return np.asarray(
            msm.get(system, element="atom", selection=atoms, group_index=True)
        )

    chain = groups(rec.ca)
    carbon, nitrogen = inputs.junctions(system, chain, rec.ca)
    junctions = vectors(system, np.column_stack((carbon, nitrogen)))
    if np.any(puw.get_value(junctions["distances"], to_unit="angstrom") > 2):
        raise ValueError("Broken peptide junction")
    atoms = msm.select(system, 'chain_id=="A" and atom_name=="H" and atom_type=="H"')
    pairs = pair_hydrogens(
        chain[rec.indices], nitrogen[rec.indices - 1], atoms, groups(atoms)
    )
    directions = vectors(system, pairs)["directions"]
    if directions.shape != (count, len(rec.indices), 3):
        raise ValueError("Changed direction axes")
    ca = msm.convert(system, to_form="molsysmt.Structures", selection=rec.ca)
    nodes = np.arange(len(rec.ca))
    trim = (len(nodes) + 9) // 10
    fits = {"whole": nodes, "interior": nodes[trim:-trim]}
    return dict(
        positions=mapping["positions"],
        pairs=pairs.tolist(),
        structure_indices=list(range(1, count)),
        errors=archive_errors(path.stem, compare(ca, rec.indices, directions, fits)),
    )


def mappings():
    digest, name = prior.FREEZE.read_text().splitlines()[0].split("  ")
    if Path(name).name != prior.PRED.name or mb.digest(prior.PRED) != digest:
        raise ValueError("Changed NH-R3 input map")
    pred = json.loads(prior.PRED.read_text())
    return {code: entry["mapping"] for code, entry in pred["predictions"].items()}


def credits():
    refs = json.loads(previous.REFERENCES.read_text())
    for key in ("kabsch76", "kabsch78"):
        yield (
            refs[key],
            "scientific_criterion",
            dict(method="MolSysMT triplet and reference fits"),
        )
    yield (
        refs["abseher"],
        "scientific_background",
        dict(motivation="reference sensitivity"),
    )
    for code, case in free.panel().items():
        context = dict(pdb=code, use="deposited N-H coordinates")
        yield case["publication"], "experimental_structures", context
        yield (
            dict(
                title="Protein Data Bank entry " + code,
                doi=f"10.2210/pdb{code}/pdb",
                type="dataset",
            ),
            "experimental_structures",
            context,
        )


def hashes():
    return {
        p.name: mb.digest(p)
        for p in (PROTOCOL, prior.PRED, free.PANEL, previous.REFERENCES)
    }


def generate(directory):
    import ackredit

    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R5 directions", context=versions) as cap,
        enm.attribution(),
    ):
        synthetic = controls()
        maps = mappings()
        panel = {
            code: protein(directory / (code + ".cif"), case, maps[code])
            for code, case in free.panel().items()
        }
        record("NH-R5 directions and rotations", [f"molsysmt:{msm.__version__}"])
        with ackredit.scope("NH-R5 coordinates and fits"):
            for ref, role, context in credits():
                key = "doi:" + ref["doi"]
                ackredit.register_item(id=key, **{"type": "article", **ref})
                ackredit.track_item(key, roles=[role], context=context)
    return dict(
        inputs=hashes(),
        versions=versions,
        controls=archive_errors("synthetic", synthetic),
        panel=panel,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    args = parser.parse_args()
    print(
        json.dumps(generate(args.coordinates), separators=(",", ":"), allow_nan=False)
    )
