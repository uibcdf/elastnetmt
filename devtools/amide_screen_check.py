"""Cross-check NH-R8 coordinates and priorities directly from ANM eigenvectors."""

import argparse
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

from . import amide_direction as direction
from . import amide_free as free
from . import amide_orientation as axes
from . import amide_screen_score as score
from . import interface_resolution as ir
from . import mbp_partner as mb


def check_order(values, flags):
    """Verify the frozen cutoff by sorting, including every boundary tie."""
    v = np.round(values.ravel(), 8)
    boundary = np.sort(v)[-((len(v) + 19) // 20)]
    np.testing.assert_array_equal(flags.ravel() == 2, v > boundary)
    np.testing.assert_array_equal(flags.ravel() == 1, v == boundary)


def check_network(model, xyz, sites, flags):
    """Use unit-RMS displacements as a separate set of points for vector changes."""
    eig = model.get_eigenvalues()[:3]
    modes = model.get_modes()[:3].copy()
    for mode in modes:
        if mode.flat[np.argmax(np.abs(mode))] < 0:
            mode *= -1
    fields = modes * np.sqrt(len(xyz))
    pairs = np.stack(
        [np.column_stack((sites + i, sites + j)) for i, j in ((-1, 0), (0, 1), (-1, 1))]
    )

    def lengths(points):
        d = msm.structure.get_distances(
            axes.structures(points),
            selection=pairs.reshape(-1, 2),
            pairs=True,
            pbc=False,
            num_threads=1,
        )
        return puw.get_value(d, to_unit="angstrom").reshape(len(points), 3, len(sites))

    initial = lengths(xyz[None])[0]
    # For a single mode, each side-vector change is linear in the coefficient.
    vector_per_angstrom = np.max(lengths(fields) / initial, axis=1)
    node_per_angstrom = np.linalg.norm(fields[:, sites], axis=2)
    scales = np.array([0.05, 0.10, 0.25, 0.50, 1.0])[:, None] * [-1, 1]
    for j, ratios in enumerate((np.ones(3), eig[0] / eig)):
        coeff = ratios[:, None, None] * scales
        for rule, unit in (
            ("node", node_per_angstrom),
            ("vector", vector_per_angstrom),
        ):
            check_order(
                np.abs(coeff[..., None]) * unit[:, None, None, :], flags[rule][j]
            )
        targets = xyz + coeff[..., None, None] * fields[:, None, None, :, :]
        distance = lengths(targets.reshape(-1, *xyz.shape))
        strain = (abs(distance - initial) / initial).max(axis=1)
        check_order(strain, flags["strain"][j])
    return int(np.prod(flags["strain"].shape))


def verify(directory):
    pred = score.read()
    maps = direction.mappings()
    total = 0
    for code, case in free.panel().items():
        path = directory / (code + ".cif")
        if mb.digest(path) != case["cif"]:
            raise ValueError("Changed NH-R3 input " + code)
        system = msm.convert(str(path), to_form="molsysmt.MolSys")
        ca = np.asarray(maps[code]["ca"])
        sites = np.asarray(maps[code]["positions"]) - maps[code]["offset"] - 1
        entry = pred["panel"][code]
        for i in entry["structure_indices"]:
            start = msm.extract(system, structure_indices=i)
            model = ir.network(start, ca, "anm12")
            flags = {
                k: np.asarray(entry["flags"][k][i])
                for k in ("strain", "node", "vector")
            }
            total += check_network(model, mb.coordinates(start)[0, ca], sites, flags)
    return total


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    args = parser.parse_args()
    with enm.attribution():
        print("Verified decisions per rule", verify(args.coordinates))
