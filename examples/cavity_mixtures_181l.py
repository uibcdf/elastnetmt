"""Fit signed ANM mixtures to L99A cavity states and test held-out structures."""

import argparse
import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import molsysmt as msm
import numpy as np
from depdigest import check_dependency
from molsysmt import pyunitwizard as puw
from smonitor import signal

from examples.cavity_calibration_181l import (
    _CPU,
    _EXPERIMENTAL,
    _HELIX,
    _PROBES,
    _PROTEIN,
    _calpha_map,
    _credit_calibration,
    _load_crystal,
    _load_pilot,
    _measure_topography,
    _record,
)
from examples.ensemble_interface_181l import (
    _capture_attribution,
    _finish_report,
    _write_json,
)

_MODES = {"intermediate": (1, 2, 3), "open": (3, 11, 13)}
_HELD_OUT = {"intermediate": "7LOF", "open": "7LX7"}
_STEPS = 3
_AMPLITUDE = "1.2 angstrom"
_HOLDOUT_REFERENCE = (
    "10.1073/pnas.2106195118",
    "Energy penalties enhance flexible receptor docking in a model cavity",
    [
        "Kamenik, A. S.",
        "Singh, I.",
        "Lak, P.",
        "Balius, T. E.",
        "Liedl, K. R.",
        "Shoichet, B. K.",
    ],
    2021,
    "held_out_experimental_controls",
)


def _fit_mixture(directions, helix_nodes, displacement):
    # Coefficients use the same unit-nodal-RMS basis as traverse_modes. The
    # truncated F-helix directions need a joint fit, even for orthogonal modes.
    vectors = directions.reshape(len(directions), -1)
    rms = np.linalg.norm(vectors, axis=1) / np.sqrt(directions.shape[1])
    local = (
        (directions[:, helix_nodes] / rms[:, None, None]).reshape(len(directions), -1).T
    )
    coefficients, _, rank, _ = np.linalg.lstsq(local, displacement.ravel(), rcond=None)
    norm = np.linalg.norm(coefficients)
    if rank != len(directions) or norm == 0 or not np.isfinite(norm):
        raise ValueError(
            "The F-helix fit requires independent modes and a finite nonzero displacement projection."
        )
    return coefficients / norm


def _axes(system, keys):
    mapping = _calpha_map(system)
    if not set(keys).issubset(mapping):
        raise ValueError(
            "The structure lacks C-alpha identities from the calibration axis."
        )
    return {
        "core": [mapping[key] for key in keys if key[0] not in _HELIX],
        "helix": [mapping[key] for key in keys if key[0] in _HELIX],
    }


def _align(system, core, reference, reference_core):
    return msm.structure.least_rmsd_fit(
        system,
        selection_fit=core,
        reference_molecular_system=reference,
        reference_selection_fit=reference_core,
        precision="double",
        **_CPU,
    )


def _rmsd(system, selection, target, target_selection):
    return msm.structure.get_rmsd(
        system,
        selection=selection,
        reference_molecular_system=target,
        reference_selection=target_selection,
        reference_structure_index=0,
        **_CPU,
    )


def _aligned_crystal(directory, pdb_id, keys, reference, axes):
    raw, receipt = _load_crystal(directory, pdb_id)
    mapping = _axes(raw, keys)
    return (
        _align(raw, mapping["core"], reference, axes["core"]),
        mapping["helix"],
        receipt,
    )


def _select_paths(scores):
    """Choose within each target and mode count using training RMSDs only."""
    groups = {}
    for (state, modes), values in scores.items():
        entries = groups.setdefault((state, len(modes)), [])
        entries.extend(
            (float(values[index]), modes, index) for index in range(1, len(values))
        )
    return [
        {
            "state": state,
            "mode_count": count,
            "matched_amplitude": _identified_structure(
                min(row for row in entries if row[2] == 1)
            ),
            "best_in_sweep": _identified_structure(min(entries)),
        }
        for (state, count), entries in groups.items()
    ]


def _identified_structure(row):
    _, modes, index = row
    return {"mode_indices": list(modes), "structure_index": index}


def _calculate(enm, topomt, pilot, calibration, crystal_dir, output):
    reference = pilot.molecular_system
    core_numbers = calibration["fit_residue_numbers"]
    if calibration["f_helix_residue_numbers"] != list(_HELIX):
        raise ValueError("The calibration must cover all nine F-helix C-alpha atoms.")
    keys = sorted(
        key for key in _calpha_map(reference) if key[0] in {*core_numbers, *_HELIX}
    )
    if len(keys) != len(core_numbers) + len(_HELIX):
        raise ValueError("The calibration axis and the 181L archive disagree.")
    axes = _axes(reference, keys)
    reference_helix = msm.get(
        reference, selection=axes["helix"], structure_indices=0, coordinates=True
    )[0]
    training = {
        state: _aligned_crystal(crystal_dir, pdb_id, keys, reference, axes)
        for state, pdb_id in _EXPERIMENTAL.items()
    }
    if {state: value[2] for state, value in training.items()} != calibration[
        "experimental_controls"
    ]:
        raise ValueError("The crystal inputs differ from the completed calibration.")

    model = enm.AnisotropicNetworkModel(
        reference,
        selection=f'{_PROTEIN} and atom_name == "CA"',
        structure_index=0,
        cutoff="12 angstrom",
        pbc=False,
    )
    position = {int(atom): i for i, atom in enumerate(model.atom_indices)}
    helix_nodes = [position[atom] for atom in axes["helix"]]
    directions = model.get_modes()
    paths, scores = [], {}
    for state, pool in _MODES.items():
        target, target_helix, _ = training[state]
        target_xyz = msm.get(
            target, selection=target_helix, structure_indices=0, coordinates=True
        )[0]
        displacement = puw.get_value(target_xyz - reference_helix, to_unit="nm")
        for modes in (*combinations(pool, 2), pool):
            weights = _fit_mixture(directions[list(modes)], helix_nodes, displacement)
            archive = f"{state}-{'-'.join(map(str, modes))}.npz"
            result = enm.traverse_modes(
                model,
                modes,
                weights=weights,
                amplitude=_AMPLITUDE,
                steps_per_direction=_STEPS,
                direction="positive",
                output_selection="all",
                interpolation_scope="component",
                interpolation_engine="vectorized",
            )
            result.save(output / archive)
            restored = enm.ModeSamples.load(output / archive)
            system = restored.molecular_system
            mapping = _axes(system, keys)
            aligned = _align(system, mapping["core"], reference, axes["core"])
            moves = _rmsd(aligned, mapping["core"], reference, axes["core"])
            training_rmsd = {
                label: _rmsd(aligned, mapping["helix"], crystal, helix)
                for label, (crystal, helix, _) in training.items()
            }
            scores[state, modes] = puw.get_value(training_rmsd[state], to_unit="nm")
            paths.append(
                (
                    aligned,
                    mapping["helix"],
                    {
                        "fit_state": state,
                        "mode_indices": list(modes),
                        "relative_weights": weights.tolist(),
                        "archive": archive,
                        "interpolation_engine": restored.parameters[
                            "interpolation_engine"
                        ],
                        "actual_nodal_rms": _record(
                            restored.nodal_rms, "mixture_nodal_rms"
                        ),
                        "core_rmsd_to_181l": _record(moves, "mixture_core_rmsd"),
                        "training_f_helix_rmsd": {
                            label: _record(value, "mixture_helix_rmsd")
                            for label, value in training_rmsd.items()
                        },
                    },
                )
            )

    winners = _select_paths(scores)
    held_out = {
        state: _aligned_crystal(crystal_dir, pdb_id, keys, reference, axes)
        for state, pdb_id in _HELD_OUT.items()
    }

    def held_out_rmsds(system, selection):
        return {
            label: _record(
                _rmsd(system, selection, crystal, helix), "mixture_helix_rmsd"
            )
            for label, (crystal, helix, _) in held_out.items()
        }

    baseline = _align(reference, axes["core"], reference, axes["core"])
    geometry = {
        "winners": winners,
        "prior_pilot_held_out_f_helix_rmsd": held_out_rmsds(baseline, axes["helix"]),
        "held_out_controls": {
            state: receipt for state, (_, _, receipt) in held_out.items()
        },
        "mixtures": [row for _, _, row in paths],
    }
    for system, helix, row in paths:
        row["held_out_f_helix_rmsd"] = held_out_rmsds(system, helix)
    _write_json(output / "geometry.json", geometry)

    anchor = msm.structure.get_center(
        reference,
        selection='group_name == "BNZ"',
        structure_indices=0,
        num_threads=1,
        parallel=False,
    )[0]
    anchor_nm = puw.get_value(anchor, to_unit="nm")

    def topology(system, index):
        report = _measure_topography(
            topomt, system, index, anchor_nm, probe_radii=_PROBES[:1]
        )
        return report["probes"][0]

    topography = {
        "held_out": {
            state: topology(crystal, 0) for state, (crystal, _, _) in held_out.items()
        },
        "prior_pilot": [
            row["topography"]["probes"][0]
            for row in calibration["structures"]
            if row["source"] == "181L"
        ],
        "mixtures": [
            {
                "fit_state": row["fit_state"],
                "mode_indices": row["mode_indices"],
                "structures": [
                    {"structure_index": index, **topology(system, index)}
                    for index in range(1, _STEPS + 1)
                ],
            }
            for system, _, row in paths
        ],
    }
    _write_json(output / "topography.json", topography)


@signal(tags=["example", "cavity", "mode-mixtures"])
def run(pilot_directory, calibration_report, experimental_directory, directory):
    """Save calibrated mode paths, held-out comparisons and DFND observations."""
    check_dependency(
        "topomt", pypi_name=None, conda_name=None, caller="181L cavity mixtures"
    )
    import topomt

    import elastnetmt as enm

    pilot, identity = _load_pilot(pilot_directory)
    raw = Path(calibration_report).read_bytes()
    calibration = json.loads(raw)
    if (
        calibration.get("schema") != "elastnetmt.example.181l_cavity_calibration@1"
        or calibration["pilot"] != identity
    ):
        raise ValueError(
            "Use the completed cavity calibration for this exact 181L archive."
        )
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    attribution = {}
    with (
        _capture_attribution(
            attribution, "181L fitted cavity mode mixtures"
        ) as recorder,
        enm.attribution(),
    ):
        _calculate(enm, topomt, pilot, calibration, experimental_directory, output)
        _credit_calibration(
            recorder, attribution, additional_references=(_HOLDOUT_REFERENCE,)
        )
    return _finish_report(
        output,
        {
            "schema": "elastnetmt.example.181l_cavity_mixtures@1",
            "producers": {p.__name__: p.__version__ for p in (enm, msm, topomt)},
            "pilot": identity,
            "calibration_sha256": sha256(raw).hexdigest(),
            "training_controls": calibration["experimental_controls"],
            "fit_residue_numbers": calibration["fit_residue_numbers"],
            "f_helix_residue_numbers": calibration["f_helix_residue_numbers"],
            "nodal_rms_design": {"maximum": _AMPLITUDE, "steps": _STEPS},
            "topography_probe_radius": _PROBES[0],
            "geometry": "geometry.json",
            "topography": "topography.json",
        },
        attribution,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot_directory", type=Path)
    parser.add_argument("calibration_report", type=Path)
    parser.add_argument("experimental_directory", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    run(
        args.pilot_directory,
        args.calibration_report,
        args.experimental_directory,
        args.directory,
    )
    print(f"Saved the mode-mixture comparison in {args.directory / 'report.json'}")


if __name__ == "__main__":
    main()
