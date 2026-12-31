"""Compare the first thermal and ProDy-heated HP35 structure across seeds."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

import ackredit
import molsysmt as msm
import numpy as np
import prody

import elastnetmt as enm
from devtools import clustenm_reference as ref
from elastnetmt import pyunitwizard as puw
from elastnetmt._private.mechanics import integration_endpoint, mechanical_fingerprint

BASELINE = (
    Path(__file__).parents[1] / "devguide/validation/2026-12-31-hp35-heating.json"
)
SEEDS = (11, 12, 13)
REPLICAS = BASELINE.with_name("2026-12-31-hp35-heating-replicates.json")


def _xyz(system):
    return puw.get_value(msm.get(system, coordinates=True), to_unit="nm")[0].copy()


def _identity(positions):
    return sha256(positions.astype("<f8").tobytes()).hexdigest()


def _equal_time(context, simulation, heating, endpoint, nodes):
    """Continue the existing direct trajectory, preserving its velocities and RNG."""
    np.testing.assert_equal(context.getStepCount(), heating["production_steps"])
    np.testing.assert_array_equal(_xyz(context), endpoint)
    heated = _xyz(simulation.context)
    np.testing.assert_allclose(
        np.linalg.norm(heated[nodes] - endpoint[nodes]) / np.sqrt(len(nodes)),
        heating["endpoint_nodal_rms_difference_nm"],
        rtol=1e-12,
    )
    direct, _, energy, _ = integration_endpoint(context, heating["heating_steps"])
    steps = heating["heating_steps"] + heating["production_steps"]
    np.testing.assert_equal(
        [context.getStepCount(), simulation.currentStep], [steps, steps]
    )
    np.testing.assert_equal(context.getTime(), simulation.context.getTime())
    return dict(
        total_steps=steps,
        time_ps=steps * 0.002,
        thermal_potential_energy_kj_mol=float(energy),
        endpoint_nodal_rms_difference_nm=float(
            np.linalg.norm(heated[nodes] - direct[nodes]) / np.sqrt(len(nodes))
        ),
        heated_sha256=_identity(heated),
        thermal_sha256=_identity(direct),
    )


def _run_one(model, source, baseline, seed, *, check_only=False, previous=None):
    proposals = []

    def observe(system):
        proposals.append(_xyz(system))
        return system

    reference = prody.ClustENM()
    reference._cycle = 1
    reference._n_cg = model.n_nodes
    reference._threshold = (None, ref._RADIUS_ANGSTROM)
    mechanics = msm.molecular_mechanics
    minimize = mechanics.potential_energy_minimization
    captured = []

    def trace(context, **options):
        candidate = _xyz(context)
        result = minimize(context, **options)
        captured.append((candidate, _xyz(context), context))
        return result

    options = {}
    if not check_only:
        simulation = ref._simulation(reference, source, no_cutoff=True)
        np.testing.assert_equal(
            mechanical_fingerprint(simulation.system),
            baseline["dynamics"]["openmm_system_sha256"],
        )
        options = dict(
            dynamics_steps=ref._INTEGRATION_STEPS,
            minimization_iterations=2200,
            time_step="2 femtoseconds",
            temperature="300 kelvin",
            friction="1/ps",
            force_tolerance="10 kJ/mol/nm",
            openmm_system=simulation.system,
            require_convergence=True,
        )
    with patch.object(mechanics, "potential_energy_minimization", trace):
        sample = ref._sample(
            model,
            observe,
            generations=1,
            max_parents=1,
            seed=seed,
            output_selection="all",
            **options,
        )
    np.testing.assert_array_equal(sample.parents, [-1, 0])
    nodes = sample.parameters["node_indices_on_output"]
    np.testing.assert_array_equal(sample.atom_indices[nodes], model.atom_indices)
    axis = puw.get_value(
        puw.quantity(np.asarray(proposals)[:, nodes], "nm"), to_unit="angstrom"
    )
    labels = reference._hc(axis)
    centers, populations = reference._centers(axis, labels)
    first = int(centers[np.argmax(populations)])
    old = baseline["generations"][0]
    np.testing.assert_equal(populations, old["cluster_populations"])
    np.testing.assert_equal(first, old["representative_proposal_indices"][0])
    retained = [
        r["proposal_index"]
        for r in sample.proposal_history
        if r["status"] == "retained"
    ]
    np.testing.assert_equal(retained, [first])
    measure = dict(
        seed=seed, proposal_index=first, proposal_sha256=_identity(proposals[first])
    )
    if check_only:
        return measure
    [(candidate, minimized, thermal)] = captured
    np.testing.assert_array_equal(candidate, proposals[first])
    [record] = sample.parameters["dynamics"]["records"]
    np.testing.assert_equal(
        record["minimization_report"],
        baseline["dynamics"]["records"][0]["minimization_report"],
    )
    np.testing.assert_equal(record["minimization_converged"], True)
    np.testing.assert_equal(
        [record["integrator_seed"], record["velocity_seed"]], [seed + 1, seed + 2]
    )
    endpoint = puw.get_value(
        msm.get(sample.molecular_system, coordinates=True, structure_indices=1),
        to_unit="nm",
    )[0]
    heating = ref._compare_heating(
        reference,
        simulation,
        puw.quantity(candidate[None], "nm"),
        record,
        minimized,
        endpoint,
        nodes,
    )
    if seed == baseline["seed"]:
        np.testing.assert_equal(heating, baseline["heating_comparison"])
    result = dict(
        **measure,
        minimized_sha256=_identity(minimized),
        velocity_seed=record["velocity_seed"],
        minimization_converged=record["minimization_converged"],
        **heating,
    )
    if previous is not None:
        np.testing.assert_equal(result, previous)
        result["equal_time"] = _equal_time(
            thermal, simulation, heating, endpoint, nodes
        )
    return result


def run(*, check_only=False, matched_seed=None):
    if matched_seed is not None and (check_only or matched_seed not in SEEDS):
        raise ValueError("Equal times require one complete archived seed")
    previous = {}
    if matched_seed is not None:
        replica_bytes = REPLICAS.read_bytes()
        previous = {row["seed"]: row for row in json.loads(replica_bytes)["replicas"]}
    commit = ref._check_revision()
    raw = BASELINE.read_bytes()
    baseline = json.loads(raw)
    fixture, source = ref._prepared_system("villin")
    np.testing.assert_equal(
        sha256(fixture.read_bytes()).hexdigest(), baseline["fixture_sha256"]
    )
    np.testing.assert_equal(commit, baseline["prody_commit"])
    with (
        ackredit.capture("Matched HP35 initialization replicas") as cap,
        enm.attribution(),
    ):
        model = enm.AnisotropicNetworkModel(source, cutoff="8 angstrom", pbc=False)
        rows = [
            _run_one(
                model,
                source,
                baseline,
                seed,
                check_only=check_only,
                previous=previous[seed] if matched_seed is not None else None,
            )
            for seed in (SEEDS if matched_seed is None else (matched_seed,))
        ]
        ref._credit_prody(commit)
    if (
        len({row["proposal_sha256"] for row in rows}) != 1
        or len({row.get("minimized_sha256") for row in rows}) != 1
    ):
        raise ValueError("Mismatched proposal or minimized geometry across replicas")
    result = dict(
        baseline_sha256=sha256(raw).hexdigest(),
        prody_commit=commit,
        fixture_sha256=baseline["fixture_sha256"],
        proposal_check_only=check_only,
        replicas=rows,
        attribution=cap.attribution.to_dict(),
    )
    if matched_seed is not None:
        result["replicas_sha256"] = sha256(replica_bytes).hexdigest()
    if not check_only:
        result.update(
            system_sha256=baseline["dynamics"]["openmm_system_sha256"],
            nonbonded_method="NoCutoff",
            minimization_report=baseline["dynamics"]["records"][0][
                "minimization_report"
            ],
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-proposals-only", action="store_true")
    mode.add_argument("--matched-seed", type=int, choices=SEEDS)
    args = parser.parse_args()
    print(
        json.dumps(
            run(check_only=args.check_proposals_only, matched_seed=args.matched_seed),
            indent=2,
            allow_nan=False,
        )
    )
