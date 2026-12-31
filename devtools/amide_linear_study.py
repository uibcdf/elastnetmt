"""NH-R6. Apply the triplet derivative on the frozen NH-R5 coordinate axes."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import amide_direction as direction
from . import amide_direction_score as prior
from . import amide_free as free
from . import amide_linear as linear
from . import mbp_partner as mb

BASE = free.BASE.with_name("2026-12-27-amide-linear")
PROTOCOL = BASE.with_name(BASE.name + "-protocol.md")
ARCHIVE = BASE.with_suffix(".json")


def hashes():
    return {
        p.name: mb.digest(p)
        for p in (PROTOCOL, direction.ARCHIVE, free.PANEL, direction.prior.PRED)
    }


def previous():
    manifest = direction.BASE.with_suffix(".sha256")
    pinned = {
        Path(name).name: digest
        for digest, name in (
            line.split("  ", 1) for line in manifest.read_text().splitlines()
        )
    }
    if mb.digest(direction.ARCHIVE) != pinned[direction.ARCHIVE.name]:
        raise ValueError("Changed NH-R5 data")
    archive = prior.read()
    prior.summarize(archive)
    return archive["panel"]


def align(system, nodes, indices):
    """Use the same proper fit for the Cα displacements and target N–H vectors."""
    fit = msm.structure.least_rmsd_fit(
        system,
        selection_fit=nodes.tolist(),
        structure_indices=indices,
        reference_structure_index=0,
        use_gpu=False,
        num_threads=1,
        return_report=True,
    )
    transforms = fit["report"]["transforms"]
    if [t["structure_index"] for t in transforms] != indices or any(
        t["reference_structure_index"] != 0 for t in transforms
    ):
        raise ValueError("Changed structure alignment")
    rotations = np.array([t["rotation"] for t in transforms])
    axis = np.arange(msm.get(system, n_atoms=True))
    vectors = msm.structure.get_vectors(
        fit["molecular_system"],
        selection=axis,
        selection_2=axis,
        pairs=True,
        structure_indices=[0] * len(indices),
        structure_indices_2=indices,
        pbc=False,
        num_threads=1,
    )
    return rotations, puw.get_value(vectors, to_unit="angstrom")


def measure(path, case, mapping, old):
    code = path.stem
    if mb.digest(path) != case["cif"]:
        raise ValueError("Changed NH-R5 coordinates " + code)
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    indices = old["structure_indices"]
    if msm.get(system, n_structures=True) != len(indices) + 1:
        raise ValueError("Changed ensemble")
    directions = direction.vectors(system, np.asarray(old["pairs"]))["directions"]
    ca = msm.convert(system, to_form="molsysmt.Structures", selection=mapping["ca"])
    xyz = mb.coordinates(ca)[0]
    sites = np.asarray(old["positions"]) - 1 - mapping["offset"]
    triplets = sites[:, None] + np.arange(-1, 2)
    nodes = np.arange(len(xyz))
    trim = (len(nodes) + 9) // 10
    errors, gaps = [], []
    for name, selection in zip(linear.FITS, (nodes, nodes[trim:-trim]), strict=True):
        rotation, displacement = align(ca, selection, indices)
        target = np.einsum("tij,tsj->tsi", rotation, directions[1:])
        finite, approx = linear.predict(
            xyz[triplets], displacement[:, triplets], directions[0], linear.FRACTIONS
        )
        for key, prediction in ((name, directions[0]), ("triplet", finite[0])):
            np.testing.assert_allclose(
                direction.error(prediction, target),
                prior.degrees(code, old["errors"], key),
                atol=direction.ATOL,
                rtol=0,
            )
        errors.append(direction.error(approx[0], target))
        gaps.append(direction.error(finite, approx))
    return direction.archive_errors("linear." + code, dict(gap=gaps, target=errors))


def generate(directory):
    import ackredit

    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R6 triplet linearization", context=versions) as cap,
        enm.attribution(),
    ):
        synthetic = linear.controls()
        old = previous()
        mappings = direction.mappings()
        panel = {
            code: measure(directory / (code + ".cif"), case, mappings[code], old[code])
            for code, case in free.panel().items()
        }
        record("NH-R6 coordinates and fits", [f"molsysmt:{msm.__version__}"])
        with ackredit.scope("NH-R6 coordinates and fits"):
            for ref, role, context in direction.credits():
                key = "doi:" + ref["doi"]
                ackredit.register_item(id=key, **{"type": "article", **ref})
                ackredit.track_item(key, roles=[role], context=context)
    return dict(
        inputs=hashes(),
        versions=versions,
        fractions=linear.FRACTIONS,
        fits=linear.FITS,
        controls=direction.archive_errors("linear.synthetic", synthetic),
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
