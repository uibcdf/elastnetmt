"""Reconstruct the two 187L mixtures using the original PharmacophoreMT archive."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm


def _xyz(samples):
    return enm.pyunitwizard.get_value(
        msm.get(samples.molecular_system, coordinates=True), to_unit="nm"
    )


def run(archive):
    """Check the actual ordered atom axis, root directions and all reconstructed atoms."""
    old = enm.SampledConformations.load(archive)
    np.testing.assert_array_equal(old.atom_indices, np.arange(2637))
    np.testing.assert_array_equal(old.parents, [-1, 0, 0])
    ranks = [0, 2, 5]
    fixed = [[1, 0, 0], [0, 1, -0.4]]
    np.testing.assert_array_equal(old.parameters["mode_indices"], ranks)
    np.testing.assert_array_equal(old.parameters["relative_coefficients"], fixed)
    options = dict(
        amplitude="0.40 angstrom",
        output_selection="all",
        interpolation_scope="component",
    )
    with (
        ackredit.capture("187L parent directions") as cap,
        enm.attribution(),
        enm.pyunitwizard.context(standard_units=["nm", "ps"]),
        TemporaryDirectory() as folder,
    ):
        model = enm.AnisotropicNetworkModel(
            old.molecular_system,
            selection='atom_name=="CA"',
            structure_index=0,
            cutoff="12 angstrom",
            pbc=False,
        )
        result = enm.sample_conformations(
            model,
            mode_indices=ranks,
            relative_coefficients=fixed,
            generations=1,
            max_parents=2,
            cluster_radius="0.001 angstrom",
            clustering="average",
            **options,
        )
        saved = Path(folder) / "sampled.npz"
        result.save(saved)
        new = enm.load_result(saved)
        np.testing.assert_array_equal(old.node_atom_indices, new.node_atom_indices)
        np.testing.assert_array_equal(old.atom_indices, new.atom_indices)
        xyz = _xyz(new)
        np.testing.assert_allclose(_xyz(old), xyz, rtol=0, atol=1e-12)
        paths = [
            enm.traverse_modes(model, [i], steps_per_direction=2, **options)
            for i in ranks
        ]
        raw = np.stack([p.mode_directions[0].ravel() for p in paths])
        nodes = new.node_atom_indices
        np.testing.assert_allclose(
            raw @ raw.T / len(nodes), np.eye(3), atol=1e-12, rtol=0
        )
        displacements = (xyz[1:, nodes] - xyz[0, nodes]).reshape(2, -1)
        projected = displacements @ raw.T / (len(nodes) * 0.04)
        weights = [row["parent_mode_coefficients"] for row in new.proposal_history]
        np.testing.assert_allclose(weights, projected, atol=1e-12, rtol=0)
        errors = []
        for i, w in enumerate(weights):
            repeat = enm.traverse_modes(
                model,
                ranks,
                weights=w,
                direction="positive",
                steps_per_direction=1,
                **options,
            )
            error = _xyz(repeat)[1] - xyz[i + 1]
            np.testing.assert_allclose(error, 0, atol=1e-12, rtol=0)
            errors.append(float(np.max(np.abs(error))))
        endpoint = 0 if weights[0][0] < 0 else 4
        np.testing.assert_allclose(_xyz(paths[0])[endpoint], xyz[1], atol=1e-12, rtol=0)
    return dict(
        input_sha256=sha256(archive.read_bytes()).hexdigest(),
        n_atoms=xyz.shape[1],
        n_nodes=len(nodes),
        cutoff_angstrom=12,
        pbc=False,
        mode_indices=ranks,
        relative_coefficients=fixed,
        options=options,
        steps_per_direction=2,
        mode_zero_structure_index=endpoint,
        projected=projected.tolist(),
        history=new.proposal_history,
        max_abs_error_nm=errors,
        archive_max_abs_error_nm=float(np.max(np.abs(xyz - _xyz(old)))),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            ackredit=ackredit.__version__,
        ),
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    print(json.dumps(run(parser.parse_args().archive), allow_nan=False, indent=2))
