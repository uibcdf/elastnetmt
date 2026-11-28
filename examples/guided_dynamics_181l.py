"""Compare guided trajectories from the parameterized 181L complex."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw


def run_case(refined, mechanical_model, directory, stride, reverse, seed, stiffness):
    """Save one seeded run and summarize the measured restraint lag."""
    start = perf_counter()
    with enm.attribution():
        path = enm.drive_mode_path(
            refined,
            openmm_system=mechanical_model,
            steps_per_interval=4 * stride,
            steps_per_update=stride,
            reverse=reverse,
            seed=seed,
            restraint_strength=f"{stiffness} kJ/mol/nm**2",
            equilibration_steps=200,
            hold_steps=120,
            release_steps=120,
        )
    elapsed = perf_counter() - start
    error = puw.get_value(path.target_rms_error, to_unit="angstrom")
    pulling_error = error[path.stages == "pull"]
    bias = puw.get_value(path.restraint_energy, to_unit="kJ/mol")
    np.testing.assert_array_equal(bias[path.stages == "release"], 0)
    q = puw.get_value(path.coefficients, to_unit="angstrom")
    fit = puw.get_value(path.realized_coefficients, to_unit="angstrom")
    sign = "reverse" if reverse else "forward"
    archive = f"{sign}-{stride}-seed-{seed}-strength-{stiffness}.npz"
    path.save(Path(directory) / archive)
    return {
        "archive": archive,
        "parameter_settings": path.parameters,
        "pull_mean_error": {"value": float(pulling_error.mean()), "unit": "angstrom"},
        "pull_final_error": {"value": float(pulling_error[-1]), "unit": "angstrom"},
        "pull_final_modal_error": {
            "value": float(np.linalg.norm(fit[path.stages == "pull"][-1] - q[-1])),
            "unit": "angstrom",
        },
        "hold_final_error": {
            "value": float(error[path.stages == "hold"][-1]),
            "unit": "angstrom",
        },
        "release_final_error": {"value": float(error[-1]), "unit": "angstrom"},
        "elapsed": {"value": elapsed, "unit": "s"},
    }


def run(refinement_directory, directory):
    """Run two speeds in both directions and a matched stiffness comparison."""
    from openmm import XmlSerializer

    directory = Path(directory)
    directory.mkdir(parents=True)
    refinement_directory = Path(refinement_directory)
    refined = enm.RefinedModePath.load(refinement_directory / "refined-complex.npz")
    model = XmlSerializer.deserialize(
        (refinement_directory / "openmm-model.xml").read_text()
    )
    cases = [
        (stride, reverse, seed, 20000)
        for stride in (20, 60)
        for reverse in (False, True)
        for seed in (11, 23)
    ]
    cases.extend((60, False, seed, 5000) for seed in (11, 23))
    results = []
    for case in cases:
        result = run_case(refined, model, directory, *case)
        results.append(result)
        print(json.dumps(result), flush=True)
    (directory / "comparison.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "refinement_directory", help="Output from refinement_181l_complex.py"
    )
    parser.add_argument(
        "directory", help="New directory for guided paths and measurements"
    )
    arguments = parser.parse_args()
    run(arguments.refinement_directory, arguments.directory)
