"""Compare step sizes and restraint strengths on one prescribed 181L path."""

import argparse
import json
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

_PROTEIN = 'molecule_type == "protein"'
_STEPS = (2, 4, 8)
_STRENGTHS = (5000, 20000)


def _protein_atom_map(sampled, prepared):
    def labels(system):
        fields = msm.get(
            system,
            element="atom",
            chain_id=True,
            group_id=True,
            group_name=True,
            atom_name=True,
        )
        keys = list(zip(*fields, strict=True))
        if len(set(keys)) != len(keys):
            raise ValueError("The bundled 181L protein must have unique atom labels.")
        return keys

    # The two bundled 181L inputs share observed atom labels and coordinates.
    prepared_indices = {key: index for index, key in enumerate(labels(prepared))}
    return np.array([prepared_indices[key] for key in labels(sampled)])


def _geometry_measurements(refined, prepared, common):
    molecular_system = refined.molecular_system
    reference = puw.get_value(msm.get(prepared, coordinates=True), to_unit="nm")[0]
    structures = puw.get_value(
        msm.get(molecular_system, structure_indices=common, coordinates=True),
        to_unit="nm",
    )
    heavy = np.asarray(msm.select(prepared, selection='atom_type != "H"'))
    bonds = np.asarray(
        msm.get(prepared, element="bond", bonded_atom_pairs=True), dtype=int
    )
    left, right = bonds[np.isin(bonds, heavy).all(axis=1)].T
    initial_lengths = np.linalg.norm(reference[left] - reference[right], axis=-1)
    lengths = np.linalg.norm(structures[:, left] - structures[:, right], axis=-1)
    max_change = np.max(np.abs(lengths - initial_lengths))

    neighbors = [set() for _ in range(len(reference))]
    for first, second in zip(left, right, strict=True):
        neighbors[first].add(second)
        neighbors[second].add(first)
    excluded = [
        bonded | set().union(*(neighbors[neighbor] for neighbor in bonded))
        for bonded in neighbors
    ]
    contacts = msm.structure.get_contacts(
        molecular_system,
        selection=heavy,
        structure_indices=common,
        threshold="2 angstroms",
        pbc=False,
        cell_list=False,
        use_gpu=False,
    )
    close_pairs = []
    for matrix in contacts:
        row, column = np.where(np.triu(matrix, k=1))
        close_pairs.append(
            sum(
                second not in excluded[first]
                for first, second in zip(heavy[row], heavy[column], strict=True)
            )
        )
    return float(10 * max_change), close_pairs, structures[:, heavy]


def run(directory):
    """Save all six paths, measurements and input correspondences."""
    directory = Path(directory)
    directory.mkdir(parents=True)
    data = msm.systems["T4 lysozyme L99A"]
    model = enm.AnisotropicNetworkModel(
        data["181l.pdb"], cutoff="12 angstroms", pbc=False, engine="rust"
    )
    prepared = msm.convert(data["t4_lysozyme_L99A.h5msm"], selection=_PROTEIN)
    results = []
    common_coefficients = None
    for strength in _STRENGTHS:
        coarse = None
        for steps in _STEPS:
            common = np.arange(0, 2 * steps + 1, steps // _STEPS[0])
            with enm.attribution():
                targets = enm.traverse_modes(
                    model,
                    [0, 2, 5],
                    weights=[1, -0.5, 0.25],
                    amplitude="1 angstrom",
                    steps_per_direction=steps,
                    output_selection=_PROTEIN,
                    interpolation_scope="component",
                )
                mapping = _protein_atom_map(targets.molecular_system, prepared)
                if common_coefficients is None:
                    common_coefficients = targets.coefficients_nm[common]
                np.testing.assert_allclose(
                    targets.coefficients_nm[common],
                    common_coefficients,
                    rtol=0,
                    atol=1e-14,
                )
                start = perf_counter()
                refined = enm.refine_mode_path(
                    targets,
                    prepared,
                    atom_map=mapping,
                    restraint_strength=f"{strength} kJ/mol/nm**2",
                    force_tolerance="10 kJ/mol/nm",
                    max_iterations=1200,
                    initialization="previous",
                )
                elapsed = perf_counter() - start
            rms = puw.get_value(refined.target_rms_error, to_unit="angstrom")
            field = puw.get_value(refined.force_field_energy, to_unit="kJ/mol")
            bias = puw.get_value(refined.restraint_energy, to_unit="kJ/mol")
            change, close, heavy_positions = _geometry_measurements(
                refined, prepared, common
            )
            if coarse is None:
                coarse = heavy_positions
            rms_from_coarse = np.sqrt(
                np.mean(np.sum((heavy_positions - coarse) ** 2, axis=-1), axis=-1)
            )
            archive = f"strength-{strength}-steps-{steps}.npz"
            refined.save(directory / archive)
            entry = {
                "archive": archive,
                "refinement": refined.parameters,
                "step_nodal_rms": {"value": 1 / steps, "unit": "angstrom"},
                "elapsed": {"value": elapsed, "unit": "s"},
                "converged": refined.converged.tolist(),
                "common_structure_indices": common.tolist(),
                "target_rms_error": {"value": rms.tolist(), "unit": "angstrom"},
                "common_heavy_rms_from_coarse": {
                    "value": (10 * rms_from_coarse).tolist(),
                    "unit": "angstrom",
                },
                "common_max_heavy_bond_change": {"value": change, "unit": "angstrom"},
                "common_nonlocal_heavy_pairs_within_2_angstrom": close,
                "force_field_energy": {"value": field.tolist(), "unit": "kJ/mol"},
                "restraint_energy": {"value": bias.tolist(), "unit": "kJ/mol"},
            }
            results.append(entry)
            print(
                f"k={strength}, steps/branch={steps}, converged={sum(refined.converged)}/{len(rms)}, "
                f"common Cα RMS mean/max={rms[common].mean():.4f}/{rms[common].max():.4f} Å, "
                f"heavy RMS from coarse max={10 * rms_from_coarse.max():.4f} Å, {elapsed:.1f} s",
                flush=True,
            )
    (directory / "comparison.json").write_text(
        json.dumps(
            {
                "molsysmt_version": msm.__version__,
                "openmm_version": version("openmm"),
                "results": results,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", help="New directory for the comparison and the six path archives"
    )
    run(parser.parse_args().directory)
