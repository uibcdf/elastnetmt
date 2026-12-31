"""Compare ClustENM selection and bounded mechanical stages on 181L and HP35."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import ackredit
import molsysmt as msm
import numpy as np
import prody
from openmm import GBSAOBCForce, NonbondedForce, unit

import elastnetmt as enm
from elastnetmt._private.mechanics import (
    mechanical_fingerprint,
    minimization_report_record,
)

_COMMIT = "cfbbacc60722074c9e91f802f04dba0caee2f1f9"
_ANGLES = [0, 0.02, 0.03, 0.55, 1.4, 1.5, 1.7, 3, 3.03, 3.08, 4.5, 4.53, 4.6]
_RADIUS_ANGSTROM = 0.31
_MAX_PARENTS = 2
_RESOURCES = ["amber99sbildn.xml", "amber99_obc.xml"]
_MINIMIZATION_BUDGET = 4
_TEMPERATURE_KELVIN = 300
_INTEGRATION_STEPS = 4


def _prepared_system(case):
    if case == "villin":
        fixture = Path(msm.systems["chicken villin HP35"]["chicken_villin_HP35.h5msm"])
        return fixture, msm.convert(str(fixture), selection="all")
    if case != "181l":
        raise ValueError(f"Unknown reference fixture {case!r}")
    fixture = Path(msm.systems["T4 lysozyme L99A"]["t4_lysozyme_L99A.h5msm"])
    source = msm.convert(str(fixture), selection='molecule_type == "protein"')
    return fixture, source


def _simulation(reference, source, *, no_cutoff=False):
    reference._topology = msm.convert(source, to_form="openmm.Topology")
    reference._force_field = _RESOURCES.copy()
    reference._sol = "imp"
    reference._platform, reference._threads = "CPU", 1
    reference._temp = _TEMPERATURE_KELVIN
    simulation = reference._prep_sim(
        enm.pyunitwizard.get_value(
            msm.get(source, coordinates=True), to_unit="angstrom"
        )[0]
    )
    if no_cutoff:
        # Keep the same atoms, constraints, resources and integrator. Both
        # contexts reinitialize from this modified system before minimization.
        forces = {
            type(force): force
            for force in simulation.system.getForces()
            if isinstance(force, (NonbondedForce, GBSAOBCForce))
        }
        for kind in (NonbondedForce, GBSAOBCForce):
            np.testing.assert_equal(
                forces[kind].getNonbondedMethod(), kind.CutoffNonPeriodic
            )
            forces[kind].setNonbondedMethod(kind.NoCutoff)
    return simulation


def _minimize_reference(simulation, candidate, record, structure_index, seed, budget):
    """Reset the simulation to a selected proposal and check its minimization."""
    integrator_seed = seed + 2 * structure_index - 1
    velocity_seed = integrator_seed + 1
    np.testing.assert_equal(record["structure_index"], structure_index)
    np.testing.assert_equal(record["integrator_seed"], integrator_seed)
    np.testing.assert_equal(record["velocity_seed"], velocity_seed)
    simulation.integrator.setRandomNumberSeed(integrator_seed)
    context = simulation.context
    context.reinitialize(preserveState=False)
    msm.set(context, coordinates=candidate)
    minimized = msm.molecular_mechanics.potential_energy_minimization(
        context,
        in_place=True,
        force_tolerance="10 kJ/mol/nm",
        max_iterations=budget,
        return_report=True,
    )
    np.testing.assert_equal(
        record["minimization_report"], minimization_report_record(minimized["report"])
    )


def _integrate_reference(simulation, record, steps):
    """Advance OpenMM directly with the verified thermal seed."""
    context = simulation.context
    context.setVelocitiesToTemperature(
        _TEMPERATURE_KELVIN * unit.kelvin, record["velocity_seed"]
    )
    simulation.step(steps)
    np.testing.assert_equal(simulation.currentStep, steps)
    energy = (
        context.getState(getEnergy=True)
        .getPotentialEnergy()
        .value_in_unit(unit.kilojoule_per_mole)
    )
    np.testing.assert_equal(record["potential_energy"]["value"], energy)
    xyz = enm.pyunitwizard.get_value(msm.get(context, coordinates=True), to_unit="nm")[
        0
    ]
    return xyz, energy


def _compare_heating(
    reference, simulation, candidate, record, minimized, endpoint, nodes
):
    """Run the pinned ProDy heating loop on the first matched representative."""
    puw = enm.pyunitwizard
    report = record["minimization_report"]
    reference._sim = True
    reference._sim_cache = None
    reference._tolerance = report["force_tolerance"]["value"]
    reference._maxIterations = report["max_iterations"]
    reference._t_steps = (0, _INTEGRATION_STEPS)
    context = simulation.context
    simulation.integrator.setRandomNumberSeed(record["integrator_seed"])
    context.reinitialize(preserveState=False)
    msm.set(context, coordinates=candidate)
    advance = simulation.step
    starts = []

    def bounded_step(steps):
        if not starts:
            xyz = msm.get(context, coordinates=True)
            starts.append(puw.get_value(xyz, to_unit="nm")[0].copy())
        if simulation.currentStep + steps > 4096 + _INTEGRATION_STEPS:
            raise RuntimeError("ProDy heating exceeded the 4096-step safety bound")
        advance(steps)

    # Supply the identical System and full-precision proposal. ProDy runs its
    # own minimizer, temperature test and production steps on that context.
    with (
        patch.object(reference, "_prep_sim", return_value=simulation),
        patch.object(simulation, "step", bounded_step),
    ):
        energy, positions = reference._min_sim(
            puw.get_value(candidate, to_unit="angstrom")[0]
        )
    if not starts or not np.isfinite(energy) or not np.isfinite(positions).all():
        raise RuntimeError("ProDy could not finish the bounded heating comparison")
    np.testing.assert_array_equal(starts[0], minimized)
    heated = puw.get_value(puw.quantity(positions, "angstrom"), to_unit="nm")
    return {
        "structure_index": record["structure_index"],
        "integrator_seed": record["integrator_seed"],
        "maximum_minimized_coordinate_difference_nm": float(
            np.max(np.abs(starts[0] - minimized))
        ),
        "heating_steps": simulation.currentStep - _INTEGRATION_STEPS,
        "production_steps": _INTEGRATION_STEPS,
        "heated_potential_energy_kj_mol": float(energy),
        "thermal_potential_energy_kj_mol": record["potential_energy"]["value"],
        "endpoint_nodal_rms_difference_nm": float(
            np.linalg.norm(heated[nodes] - endpoint[nodes]) / np.sqrt(len(nodes))
        ),
    }


def _sample(model, observe, *, generations, max_parents=_MAX_PARENTS, **options):
    return enm.sample_conformations(
        model,
        mode_indices=[0, 2],
        relative_coefficients=np.column_stack((np.cos(_ANGLES), np.sin(_ANGLES))),
        amplitude="0.25 angstrom",
        cluster_radius=enm.pyunitwizard.quantity(_RADIUS_ANGSTROM, "angstrom"),
        generations=generations,
        max_parents=max_parents,
        clustering="average",
        representative="prody",
        refine=observe,
        **options,
    )


def compare(
    *,
    lineage=False,
    case="181l",
    budget=_MINIMIZATION_BUDGET,
    seed=11,
    archive=None,
    no_cutoff=False,
    compare_heating=False,
):
    fixture, source = _prepared_system(case)
    model = enm.AnisotropicNetworkModel(source, cutoff="8 angstrom", pbc=False)
    puw = enm.pyunitwizard
    proposals = []
    reference = prody.ClustENM()
    options = {}
    if lineage:
        simulation = _simulation(reference, source, no_cutoff=no_cutoff)
        options = dict(
            dynamics_steps=_INTEGRATION_STEPS,
            minimization_iterations=budget,
            time_step="2 femtoseconds",
            temperature=f"{_TEMPERATURE_KELVIN} kelvin",
            friction="1/ps",
            force_tolerance="10 kJ/mol/nm",
            openmm_system=simulation.system,
            seed=seed,
        )

    def observe(system):
        xyz = msm.get(system, coordinates=True)
        proposals.append(puw.get_value(xyz, to_unit="nm")[0].copy())
        return system

    sampled = _sample(model, observe, generations=2, **options)
    if lineage:
        with TemporaryDirectory() as directory:
            path = archive or Path(directory) / "lineage.npz"
            sampled.save(path)
            sampled = enm.SampledConformations.load(path)
        np.testing.assert_equal(sampled.seed, seed)
        np.testing.assert_array_equal(sampled.generations, [0, 1, 1, 2, 2])
        np.testing.assert_equal(sampled.parents[0], -1)
        dynamics = sampled.parameters["dynamics"]
        np.testing.assert_equal(
            dynamics["openmm_system_sha256"], mechanical_fingerprint(simulation.system)
        )
    actual = puw.get_value(
        msm.get(sampled.molecular_system, coordinates=True), to_unit="nm"
    )
    initial = msm.get(source, selection=sampled.atom_indices, coordinates=True)
    np.testing.assert_array_equal(actual[0], puw.get_value(initial, to_unit="nm")[0])
    reference._n_cg = model.n_nodes
    nodes = sampled.parameters["node_indices_on_output"]
    np.testing.assert_array_equal(sampled.atom_indices[nodes], model.atom_indices)
    counts = sampled.parameters["proposals_per_generation"]
    np.testing.assert_array_equal(counts, [len(_ANGLES), _MAX_PARENTS * len(_ANGLES)])
    np.testing.assert_equal(len(proposals), sum(counts))
    reference._threshold = (None,) + (_RADIUS_ANGSTROM,) * len(counts)
    reports = []
    heating = None
    start = 0
    parents = np.array([0])
    for generation, count in enumerate(counts, start=1):
        reference._cycle = generation
        candidates = np.asarray(proposals[start : start + count])
        # Measure every draw from its recorded parent, including evolved parents.
        parent_for_draw = np.repeat(parents, len(_ANGLES))
        displacement = candidates[:, nodes] - actual[parent_for_draw][:, nodes]
        amplitudes = np.linalg.norm(displacement, axis=(1, 2)) / np.sqrt(model.n_nodes)
        np.testing.assert_allclose(amplitudes, 0.025, atol=1e-12, rtol=0)
        axis = puw.get_value(
            puw.quantity(candidates[:, nodes], "nm"), to_unit="angstrom"
        )
        labels = reference._hc(axis)
        centers, population = reference._centers(axis, labels)
        # Both paths use the same measured clusters and size-limited parent budget.
        ranked = sorted(
            range(len(centers)),
            key=lambda i: (-population[i], np.flatnonzero(labels == i)[0]),
        )[:_MAX_PARENTS]
        selected = centers[ranked]
        indices = np.flatnonzero(sampled.generations == generation)
        np.testing.assert_array_equal(
            sampled.parents[indices], parent_for_draw[selected]
        )
        parents = indices
        retained = actual[indices]
        if lineage:
            endpoints = []
            shifts = []
            for proposal, index in zip(selected, indices, strict=True):
                record = dynamics["records"][index - 1]
                candidate = puw.quantity(candidates[proposal][None], "nm")
                _minimize_reference(
                    simulation, candidate, record, int(index), seed, budget
                )
                minimized = puw.get_value(
                    msm.get(simulation.context, coordinates=True), to_unit="nm"
                )[0]
                xyz, _ = _integrate_reference(simulation, record, _INTEGRATION_STEPS)
                endpoints.append(xyz)
                if compare_heating and index == 1:
                    heating = _compare_heating(
                        reference, simulation, candidate, record, minimized, xyz, nodes
                    )
                shifts.append(
                    {
                        "structure_index": int(index),
                        "minimization_nm": float(
                            np.linalg.norm(
                                minimized[nodes] - candidates[proposal, nodes]
                            )
                            / np.sqrt(model.n_nodes)
                        ),
                        "integration_nm": float(
                            np.linalg.norm(xyz[nodes] - minimized[nodes])
                            / np.sqrt(model.n_nodes)
                        ),
                    }
                )
            expected = np.stack(endpoints)
        else:
            expected = candidates[selected]
        np.testing.assert_array_equal(retained, expected)
        reports.append(
            {
                "generation": generation,
                "proposal_count": count,
                "maximum_nodal_rms_error_nm": float(np.max(np.abs(amplitudes - 0.025))),
                "cluster_populations": population,
                "representative_proposal_indices": selected.tolist(),
                **({"nodal_rms_displacements": shifts} if lineage else {}),
                "maximum_coordinate_difference_nm": float(
                    np.max(np.abs(retained - expected))
                ),
            }
        )
        start += count
    if lineage and case == "181l" and seed == 11 and budget == 4 and not no_cutoff:
        np.testing.assert_array_equal(sampled.parents, [-1, 0, 0, 2, 1])
        np.testing.assert_equal(sampled.minimization_summary["budget_exhausted"], 4)
        np.testing.assert_equal(
            [row["representative_proposal_indices"] for row in reports],
            [[1, 5], [14, 8]],
        )
    return {
        "case": case,
        "fixture_sha256": hashlib.sha256(fixture.read_bytes()).hexdigest(),
        "prody_commit": _COMMIT,
        "n_nodes": model.n_nodes,
        "parents": sampled.parents.tolist(),
        "generations": reports,
        **({"heating_comparison": heating} if heating else {}),
        **(
            {
                "seed": seed,
                "nonbonded_method": "NoCutoff" if no_cutoff else "CutoffNonPeriodic",
                "minimization_summary": sampled.minimization_summary,
                "dynamics": dynamics,
                "force_field_resources": _RESOURCES,
                "n_atoms": simulation.system.getNumParticles(),
                "molsysmt_version": msm.__version__,
            }
            if lineage
            else {}
        ),
    }


def compare_mechanics(integration_steps=0):
    fixture, source = _prepared_system("181l")
    puw = enm.pyunitwizard
    mechanics = msm.molecular_mechanics
    minimize = mechanics.potential_energy_minimization
    seed = 11
    reference = prody.ClustENM()
    simulation = _simulation(reference, source)
    system = simulation.system
    captured = []

    def observe(context, **options):
        candidate = msm.get(context, coordinates=True)
        result = minimize(context, **options)
        coordinates = puw.get_value(msm.get(context, coordinates=True), to_unit="nm")
        energy = puw.get_value(
            mechanics.get_potential_energy(context), to_unit="kJ/mol"
        )
        captured.append((candidate, coordinates, energy, context))
        return result

    model = enm.AnisotropicNetworkModel(source, cutoff="8 angstrom", pbc=False)
    with patch.object(mechanics, "potential_energy_minimization", observe):
        result = enm.sample_conformations(
            model,
            mode_indices=[0, 2],
            relative_coefficients=[[1, -0.5]],
            amplitude="0.2 angstrom",
            generations=1,
            max_parents=1,
            clustering="average",
            representative="prody",
            dynamics_steps=max(1, integration_steps),
            temperature=f"{_TEMPERATURE_KELVIN} kelvin",
            friction="1/ps",
            time_step="2 femtoseconds",
            minimization_iterations=_MINIMIZATION_BUDGET,
            openmm_system=system,
            seed=seed,
        )
    [(candidate, actual, energy, context)] = captured
    record = result.parameters["dynamics"]
    [representative] = record["records"]
    _minimize_reference(
        simulation, candidate, representative, 1, seed, _MINIMIZATION_BUDGET
    )
    expected = puw.get_value(
        msm.get(simulation.context, coordinates=True), to_unit="nm"
    )
    expected_energy = puw.get_value(
        mechanics.get_potential_energy(simulation.context), to_unit="kJ/mol"
    )
    np.testing.assert_equal(
        record["openmm_system_sha256"], mechanical_fingerprint(system)
    )
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_equal(energy, expected_energy)
    report = {
        "fixture_sha256": hashlib.sha256(fixture.read_bytes()).hexdigest(),
        "prody_commit": _COMMIT,
        "force_field_resources": _RESOURCES,
        "n_atoms": system.getNumParticles(),
        "openmm_system_sha256": record["openmm_system_sha256"],
        "n_constraints": record["constraint_count"],
        "minimization_reports": record["records"],
        "maximum_minimized_coordinate_difference_nm": float(
            np.max(np.abs(actual - expected))
        ),
        "minimized_potential_energy_kj_mol": float(energy),
        "potential_energy_difference_kj_mol": float(abs(energy - expected_energy)),
    }
    if integration_steps:
        expected_endpoint, reference_energy = _integrate_reference(
            simulation, representative, integration_steps
        )
        endpoint = puw.get_value(
            msm.get(result.molecular_system, coordinates=True), to_unit="nm"
        )[representative["structure_index"]]
        np.testing.assert_array_equal(endpoint, expected_endpoint)
        final_energy = representative["potential_energy"]["value"]
        np.testing.assert_equal(context.getStepCount(), integration_steps)
        elapsed = context.getState().getTime().value_in_unit(unit.picosecond)
        reference_time = (
            simulation.context.getState().getTime().value_in_unit(unit.picosecond)
        )
        np.testing.assert_equal(elapsed, reference_time)
        report["integration"] = {
            "integrator": record["integrator"],
            "platform": record["platform"],
            "openmm_version": record["openmm_version"],
            "velocity_initialization": "thermal",
            "temperature": record["temperature"],
            "friction": record["friction"],
            "time_step": record["time_step"],
            "integrator_seed": representative["integrator_seed"],
            "velocity_seed": representative["velocity_seed"],
            "steps": integration_steps,
            "elapsed_ps": elapsed,
            "maximum_endpoint_difference_nm": float(
                np.max(np.abs(endpoint - expected_endpoint))
            ),
            "potential_energy_kj_mol": final_energy,
            "potential_energy_difference_kj_mol": float(
                abs(final_energy - reference_energy)
            ),
        }
    return report


def compare_cutoffs(trace_path):
    """Isolate the two HP35 proposals before thermal initialization."""
    if __package__:
        from .clustenm_cutoff import study
    else:
        from clustenm_cutoff import study

    fixture, source = _prepared_system("villin")
    model = enm.AnisotropicNetworkModel(source, cutoff="8 angstrom", pbc=False)
    proposals = []

    def observe(system):
        xyz = msm.get(system, coordinates=True)
        proposals.append(enm.pyunitwizard.get_value(xyz, to_unit="nm")[0].copy())
        return system

    sampled = _sample(model, observe, generations=1, seed=11, output_selection="all")
    xyz = msm.get(sampled.molecular_system, coordinates=True)
    starts = enm.pyunitwizard.get_value(xyz, to_unit="nm")[1:]
    np.testing.assert_array_equal(sampled.atom_indices, np.arange(starts.shape[1]))
    np.testing.assert_array_equal(starts, np.asarray(proposals)[[1, 5]])
    simulation = _simulation(prody.ClustENM(), source)
    return {
        "fixture_sha256": hashlib.sha256(fixture.read_bytes()).hexdigest(),
        "prody_commit": _COMMIT,
        "seed": sampled.seed,
        "proposal_indices": [1, 5],
        "force_field_resources": _RESOURCES,
        **study(simulation.system, starts, trace_path, seed=sampled.seed),
    }


def _check_revision():
    commit = subprocess.run(
        ["git", "-C", str(Path(prody.__file__).resolve().parent), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if commit != _COMMIT:
        raise ValueError(f"Load ProDy from the reference checkout at {_COMMIT}")
    return commit


def _credit_prody(commit):
    with ackredit.scope("Executed ProDy reference stage"):
        item_id = f"software:prody:{commit}"
        ackredit.register_item(
            id=item_id,
            type="software",
            title="ProDy",
            version=commit,
            url=f"https://github.com/prody/ProDy/tree/{commit}",
        )
        ackredit.track_item(
            item_id,
            roles=["executed_software"],
            context={"software": "ProDy", "version": commit},
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument(
        "--cutoff-study",
        action="store_true",
        help="Compare HP35 minimizations at fixed starts across nonbonded and GBSA cutoffs",
    )
    parser.add_argument(
        "--traces",
        type=Path,
        help="Write the full native callback traces for --cutoff-study",
    )
    stage.add_argument(
        "--lineage",
        action="store_true",
        help="Replay cluster selection, parentage and short dynamics for two generations",
    )
    stage.add_argument(
        "--minimization",
        action="store_true",
        help="Compare one bounded minimization under the ProDy mechanical recipe",
    )
    stage.add_argument(
        "--integration",
        action="store_true",
        help="Compare four Langevin steps from matched minimized structures and seeds",
    )
    parser.add_argument("--case", choices=("181l", "villin"))
    parser.add_argument("--max-iterations", type=int)
    parser.add_argument("--seed", type=int)
    parser.add_argument(
        "--no-cutoff",
        action="store_true",
        help="Use the alternative ANMD nonbonded treatment for both replay paths",
    )
    parser.add_argument("--archive", type=Path, help="Keep the reopened lineage NPZ")
    parser.add_argument(
        "--compare-heating",
        action="store_true",
        help="Compare ProDy heating on the first representative, requiring identical minimized starts",
    )
    parser.add_argument(
        "--require-convergence",
        action="store_true",
        help="Exit unsuccessfully after reporting if any representative lacks confirmed convergence",
    )
    args = parser.parse_args()
    if args.traces and not args.cutoff_study:
        parser.error("--traces requires --cutoff-study")
    args.case = args.case or ("villin" if args.cutoff_study else "181l")
    if args.cutoff_study and args.case != "villin":
        parser.error("--cutoff-study uses the two fixed villin HP35 proposals")
    if args.cutoff_study and (args.seed is not None or args.max_iterations is not None):
        parser.error("--cutoff-study fixes seed 11 and the 2200-iteration budget")
    if not args.lineage and (
        (args.case != "181l" and not args.cutoff_study)
        or args.max_iterations not in (None, _MINIMIZATION_BUDGET)
        or args.seed not in (None, 11)
        or args.archive
        or args.no_cutoff
        or args.compare_heating
        or args.require_convergence
    ):
        parser.error(
            "case, seed, budget, archive, heating and convergence options require --lineage"
        )
    if args.seed is None:
        args.seed = 11
    if args.max_iterations is None:
        args.max_iterations = _MINIMIZATION_BUDGET
    if args.max_iterations < 1 or args.seed < 0:
        parser.error("use a positive iteration budget and a nonnegative seed")
    commit = _check_revision()
    with (
        ackredit.capture(f"{args.case.upper()} matched ClustENM stages") as provenance,
        enm.attribution(),
    ):
        if args.cutoff_study:
            report = compare_cutoffs(args.traces)
        elif args.integration or args.minimization:
            report = compare_mechanics(
                integration_steps=_INTEGRATION_STEPS if args.integration else 0
            )
        else:
            report = compare(
                lineage=args.lineage,
                case=args.case,
                budget=args.max_iterations,
                seed=args.seed,
                archive=args.archive,
                no_cutoff=args.no_cutoff,
                compare_heating=args.compare_heating,
            )
        _credit_prody(commit)
    report["ackredit"] = provenance.attribution.to_dict()
    print(json.dumps(report, indent=2))
    if args.require_convergence:
        summary = report["minimization_summary"]
        if summary["converged"] != summary["representatives"]:
            raise SystemExit("Incomplete convergence of the selected representatives")


if __name__ == "__main__":
    main()
