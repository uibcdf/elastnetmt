"""NH-R7 follow-up. Replay the 2JUO position 71 outlier by traversal."""

import argparse
import csv
import sys
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

from . import amide_direction as direction
from . import amide_direction_score as prior
from . import amide_linear as linear
from . import amide_modal_score as score
from . import amide_modal_study as study
from . import mbp_partner as mb


def inspect(path):
    """Verify both signs at five fixed RMS levels and inspect the Cα angle."""
    code, index, mode, position = "2JUO", 9, 2, 71
    if mb.digest(path) != study.free.panel()[code]["cif"]:
        raise ValueError("Expected the NH-R3 2JUO coordinates")
    archive = score.read()
    score.validate(archive)
    saved = archive["panel"][code]["structures"][index]
    old = study.previous.previous()[code]
    site = old["positions"].index(position)
    mapping = direction.mappings()[code]
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    u = direction.vectors(system, np.asarray(old["pairs"]))["directions"][index, site]
    model = study.ir.network(
        msm.extract(system, structure_indices=index), np.array(mapping["ca"]), "anm12"
    )
    with enm.attribution():
        result = enm.traverse_modes(
            model,
            modes=[mode],
            amplitude="1 angstrom",
            steps_per_direction=20,
            output_selection=None,
        )
    v = result.mode_directions[0]
    orientation = int(np.sign(v.flat[np.argmax(abs(v))]))
    np.testing.assert_array_equal(result.node_atom_indices, model.atom_indices)
    triad = result.node_indices_on_output[
        position - 1 - mapping["offset"] + np.arange(-1, 2)
    ]
    samples = result.molecular_system
    center = 20
    indices = [center] + [
        center + int(round(a * 20)) * orientation * s
        for a in study.GRID
        for s in study.SIGNS
    ]
    angle = msm.structure.get_angles(samples, triplets=[triad.tolist()], pbc=False)
    angle = puw.get_value(angle, to_unit="degree")[indices, 0]
    xyz = mb.coordinates(samples)[indices][:, triad]
    d = msm.structure.get_vectors(
        samples,
        selection=triad,
        selection_2=triad,
        pairs=True,
        structure_indices=[center] * 10,
        structure_indices_2=indices[1:],
        pbc=False,
        num_threads=1,
    )
    d = puw.get_value(d, to_unit="angstrom")
    finite, approx = linear.predict(xyz[0:1], d[:, None], u[None], [1])
    gap = direction.error(finite, approx).ravel()
    expected = prior.degrees(f"modal.{code}.{index}", saved, "gap")[mode, 0, :, :, site]
    np.testing.assert_allclose(gap, expected.ravel(), atol=direction.ATOL, rtol=0)
    # The second singular value vanishes when the triangle becomes collinear.
    singular = np.linalg.svdvals(xyz - xyz.mean(axis=1, keepdims=True))
    if np.any(singular[:, 1] <= singular[:, 0] * 1e-8):
        raise ValueError("Unresolved triplet plane")
    observed = puw.get_value(result.nodal_rms, to_unit="angstrom")[indices]
    np.testing.assert_allclose(
        observed, np.r_[0, np.repeat(study.GRID, 2)], atol=study.ir.ATOL, rtol=0
    )
    for i, source in enumerate(indices):
        yield dict(
            code=code,
            structure_index=index,
            position=position,
            mode=mode,
            sign=int(np.sign(source - center)) * orientation,
            length_unit="angstrom",
            rms=float(observed[i]),
            angle_unit="degree",
            ca_angle=float(angle[i]),
            axis_ratio=float(singular[i, 1] / singular[i, 0]),
            gap=0.0 if not i else float(gap[i - 1]),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    args = parser.parse_args()
    rows = list(inspect(args.coordinates))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
