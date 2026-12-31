"""Replay bounded restarts for both 1 nm HP35 representative starts."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
from openmm import app, unit

import elastnetmt as enm
from devtools import clustenm_cutoff as original
from elastnetmt._private.mechanics import (
    mechanical_fingerprint,
    minimization_report_record,
)

BASELINE = (
    Path(__file__).parents[1] / "devguide/validation/2026-12-26-hp35-cutoffs.json"
)
ANGLES = (0, 0.02, 0.03, 0.55, 1.4, 1.5, 1.7, 3, 3.03, 3.08, 4.5, 4.53, 4.6)
BUDGET = 2200
TOLERANCE = "10 kJ/mol/nm"


def _starts(source, expected):
    def observe(system):
        proposals.append(original._coordinates(system))
        return system

    proposals = []
    model = enm.AnisotropicNetworkModel(source, cutoff="8 angstrom", pbc=False)
    sampled = enm.sample_conformations(
        model,
        mode_indices=[0, 2],
        relative_coefficients=np.column_stack((np.cos(ANGLES), np.sin(ANGLES))),
        amplitude="0.25 angstrom",
        cluster_radius="0.31 angstrom",
        generations=1,
        max_parents=2,
        clustering="average",
        representative="prody",
        refine=observe,
        seed=expected["seed"],
        output_selection="all",
    )
    xyz = enm.pyunitwizard.get_value(
        msm.get(sampled.molecular_system, coordinates=True), to_unit="nm"
    )
    indices = expected["proposal_indices"]
    np.testing.assert_array_equal(xyz[1:], np.asarray(proposals)[indices])
    np.testing.assert_array_equal(sampled.parents, [-1, 0, 0])
    return xyz[1:], model.atom_indices


def _attempt(context, start, atom_indices, remaining):
    report = msm.molecular_mechanics.potential_energy_minimization(
        context,
        in_place=True,
        return_report=True,
        history_stride=128,
        max_iterations=remaining,
        force_tolerance=TOLERANCE,
    )["report"]
    projected = original._coordinates(context)
    delta = projected[atom_indices] - start[atom_indices]
    return dict(
        budget=remaining,
        report=minimization_report_record(report),
        projected_coordinate_sha256=sha256(projected.tobytes()).hexdigest(),
        potential_kj_mol=original._energy(context),
        nodal_rms_from_start_nm=float(np.linalg.norm(delta) / np.sqrt(len(delta))),
    )


def run(max_budget, max_restarts=1):
    import ackredit

    expected = json.loads(BASELINE.read_text())
    pinned = expected["cases"]["cutoff"]
    fixture = Path(msm.systems["chicken villin HP35"]["chicken_villin_HP35.h5msm"])
    fixture_sha = sha256(fixture.read_bytes()).hexdigest()
    if fixture_sha != expected["fixture_sha256"]:
        raise ValueError("The prepared HP35 source does not match the reference")
    source = msm.convert(str(fixture), selection="all")
    topology = msm.convert(source, to_form="openmm.Topology")
    forcefield = app.ForceField(*expected["force_field_resources"])
    system = forcefield.createSystem(
        topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
    )
    fingerprint = mechanical_fingerprint(system)
    if fingerprint != pinned["system_sha256"]:
        raise ValueError(f"Unexpected mechanical fingerprint {fingerprint}")
    with ackredit.capture("HP35 bounded restarts") as cap, enm.attribution():
        starts, nodes = _starts(source, expected)
        context = original._context(system, starts[0])
        rows = []
        for start, case in zip(starts, pinned["representatives"], strict=True):
            digest = sha256(start.tobytes()).hexdigest()
            if digest != case["initial_coordinates_sha256"]:
                raise ValueError(f"Unexpected HP35 representative coordinates {digest}")
            original._reset(context, start, case["integrator_seed"])
            first = _attempt(context, start, nodes, max_budget)
            report = first["report"]
            if max_budget == BUDGET:
                np.testing.assert_allclose(
                    first["potential_kj_mol"],
                    case["projected_potential_kj_mol"],
                    atol=1e-9,
                    rtol=0,
                )
            remaining = max_budget - report["iterations"]
            attempts = []
            stop = "restart_limit"
            for _ in range(max_restarts):
                if report["converged"] or not remaining or not report["iterations"]:
                    stop = report["stop_reason"]
                    break
                attempt = _attempt(context, start, nodes, remaining)
                attempts.append(attempt)
                previous = report["force_rms"]["value"]
                report = attempt["report"]
                remaining -= report["iterations"]
                if remaining < 0:
                    raise ValueError("Restart exceeded the shared observation budget")
                if report["converged"] or not remaining or not report["iterations"]:
                    stop = report["stop_reason"]
                    break
                if report["force_rms"]["value"] >= previous:
                    stop = "objective_rms_did_not_decrease"
                    break
            rows.append(
                dict(
                    structure_index=case["structure_index"],
                    start_sha256=digest,
                    first=first,
                    restart=attempts[0] if attempts else None,
                    further_restarts=attempts[1:],
                    remaining_budget=remaining,
                    stop=stop,
                )
            )
    return dict(
        prepared_sha256=fixture_sha,
        mechanical_fingerprint=fingerprint,
        overall_budget=max_budget,
        max_restarts=max_restarts,
        constraints=system.getNumConstraints(),
        rows=rows,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget", type=int, default=BUDGET)
    parser.add_argument("--max-restarts", type=int, default=1)
    args = parser.parse_args()
    if not 1 <= args.budget <= BUDGET:
        parser.error("the budget must be between 1 and 2200")
    if not 0 <= args.max_restarts <= args.budget:
        parser.error("restart count must fit within the total budget")
    print(json.dumps(run(args.budget, args.max_restarts), allow_nan=False, indent=2))
