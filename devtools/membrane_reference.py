"""Compare generated 1K4C lattices and reduced operators with pinned ProDy."""

import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import molsysmt as msm
import numpy as np
from scipy.spatial.transform import Rotation

from elastnetmt import (
    AnisotropicNetworkModel,
    GaussianNetworkModel,
    PreparedMembrane,
    explicit_membrane,
)
from elastnetmt import (
    pyunitwizard as puw,
)

_PRODY_COMMIT = "cfbbacc60722074c9e91f802f04dba0caee2f1f9"
_SITE_COUNTS = {"SC": 15, "FCC": 40, "SH": 14}


def _coordinates(system, selection="all"):
    quantity = msm.get(system, selection=selection, coordinates=True)
    return puw.get_value(quantity, to_unit="angstrom")[0]


def _center(system, atoms):
    center = msm.structure.get_center(system, selection=atoms, structure_indices=0)
    return puw.get_value(center, to_unit="angstrom")[0, 0]


def _projector(operator):
    values, vectors = np.linalg.eigh(operator)
    indices = np.flatnonzero(values > 1e-10)
    if len(indices) < 5:
        raise AssertionError("the comparison needs five positive modes")
    modes = vectors[:, indices[:5]]
    return modes @ modes.T


def compare():
    """Return componentwise maxima for the matched and rigidly rotated controls."""
    import prody
    from membranemt import prepare_membrane_lattice, rebuild_membrane_lattice
    from prody.dynamics.exanm import buildReducedHessian
    from prody.dynamics.exgnm import buildReducedKirchhoff

    source = msm.convert(
        msm.systems["Potassium channel KcsA"]["1k4c.pdb"],
        to_form="molsysmt.MolSys",
    )
    atoms = msm.select(source, selection='atom_name == "CA"')[:28]
    selection = f"atom_index in {atoms}"
    center = _center(source, atoms)
    coordinates = _coordinates(source, atoms) - center
    rotation = Rotation.from_rotvec([0.38, -0.52, 0.79]).as_matrix()
    translation = np.array([13.0, -25.0, 17.0])
    moved = msm.structure.translate(
        msm.structure.rotate(source, rotation=rotation),
        translation=puw.quantity(translation, "angstrom"),
    )

    report = {}
    with TemporaryDirectory() as directory:
        for lattice, site_count in _SITE_COUNTS.items():
            archive = Path(directory) / f"{lattice}.npz"
            reference = prody.exANM()
            reference.buildMembrane(
                coordinates.copy(),
                low=-6,
                high=6,
                Ri=4,
                R=15,
                r=3,
                lat=lattice,
                exr=4,
                hull=False,
                center=False,
            )
            expected = reference.getMembrane().getCoords()
            combined = np.concatenate((coordinates, expected))
            retained = np.arange(len(combined)) < len(coordinates)
            options = dict(
                selection=atoms,
                lattice=lattice.lower(),
                slab_bounds="[-6, 6] angstrom",
                inner_radius="4 angstrom",
                outer_radius="15 angstrom",
                spacing="6 angstrom",
                exclusion_distance="4 angstrom",
            )
            original = prepare_membrane_lattice(
                source, center=puw.quantity(center, "angstrom"), **options
            )
            actual = _coordinates(original.molecular_system) - center
            assert len(actual) == site_count
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)
            rotated = prepare_membrane_lattice(
                moved,
                center=puw.quantity(rotation @ center + translation, "angstrom"),
                normal=rotation[:, 2],
                in_plane=rotation[:, 0],
                **options,
            )
            coordinates_rotated = _coordinates(rotated.molecular_system)
            np.testing.assert_allclose(
                coordinates_rotated,
                (expected + center) @ rotation.T + translation,
                rtol=0,
                atol=1e-12,
            )
            PreparedMembrane.from_lattice(rotated).save(archive)
            saved = PreparedMembrane.load(archive)
            rebuilt = PreparedMembrane.from_lattice(
                rebuild_membrane_lattice(moved, saved.parameters["lattice"])
            )
            assert rebuilt.parameters == saved.parameters
            report[lattice] = {"sites": site_count}
            for name, factory, build, basis in (
                (
                    "GNM",
                    GaussianNetworkModel,
                    buildReducedKirchhoff,
                    np.eye(len(atoms)),
                ),
                (
                    "ANM",
                    AnisotropicNetworkModel,
                    buildReducedHessian,
                    np.kron(np.eye(len(atoms)), rotation),
                ),
            ):
                model = factory(
                    moved, selection=selection, pbc=False, cutoff="14 angstrom"
                )
                prior = explicit_membrane(model, saved)
                replay = explicit_membrane(model, rebuilt)
                matrix = replay.get_force_constant_matrix()
                np.testing.assert_array_equal(prior.atom_indices, replay.atom_indices)
                np.testing.assert_array_equal(prior.get_force_constant_matrix(), matrix)
                target = basis @ build(combined, retained, 14.0, 1.0) @ basis.T
                projector = _projector(matrix)
                target_projector = _projector(target)
                np.testing.assert_allclose(matrix, target, rtol=0, atol=1e-12)
                np.testing.assert_allclose(
                    projector, target_projector, rtol=0, atol=1e-11
                )
                report[lattice][name] = {
                    "operator_max_abs": float(np.max(np.abs(matrix - target))),
                    "five_mode_projector_max_abs": float(
                        np.max(np.abs(projector - target_projector))
                    ),
                }
    return report


if __name__ == "__main__":
    import prody

    commit = subprocess.run(
        ["git", "-C", str(Path(prody.__file__).resolve().parent), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if commit != _PRODY_COMMIT:
        raise ValueError(f"Load ProDy from reference checkout {_PRODY_COMMIT}")
    print(json.dumps(compare(), indent=2))
