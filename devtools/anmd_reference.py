"""Compare ANMD proposal and constrained minimization stages on prepared proteins."""

import argparse
import hashlib
import io
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import ackredit
import molsysmt as msm
import numpy as np
import openmm
import prody
from openmm import app, unit

import elastnetmt as enm
from elastnetmt._ackredit import record

_PRODY_COMMIT = "cfbbacc60722074c9e91f802f04dba0caee2f1f9"
_FORCE_TOLERANCE = "10 kJ/mol/nm"
_MAX_ITERATIONS = 4
_CASES = {
    "181l": (
        "T4 lysozyme L99A",
        "t4_lysozyme_L99A.h5msm",
        'molecule_type == "protein"',
    ),
    "villin": ("chicken villin HP35", "chicken_villin_HP35.h5msm", "all"),
}


def _coordinates(system, unit="nm"):
    return enm.pyunitwizard.get_value(msm.get(system, coordinates=True), to_unit=unit)


def _context(system, start):
    return msm.convert(
        system,
        to_form="openmm.Context",
        coordinates=enm.pyunitwizard.quantity(start[None], "nm"),
        platform="CPU",
    )


def _reference_atoms(source):
    with TemporaryDirectory() as directory:
        path = Path(directory) / "prepared.pdb"
        msm.convert(source, to_form=str(path))
        atoms = prody.parsePDBStream(io.StringIO(path.read_text()))
    names, groups, chains = msm.get(
        source, element="atom", atom_name=True, group_id=True, chain_id=True
    )
    np.testing.assert_array_equal(atoms.getNames(), names)
    np.testing.assert_array_equal(atoms.getResnums(), np.asarray(groups, dtype=int))
    np.testing.assert_array_equal(atoms.getChids(), chains)
    atoms.setCoords(_coordinates(source, "angstrom")[0])
    return atoms


def _reference_minima(system, proposals, max_iterations):
    puw = enm.pyunitwizard
    coordinates, energies, reports = [], [], []
    for start in proposals:
        context = _context(system, start)
        outcome = msm.molecular_mechanics.potential_energy_minimization(
            context,
            in_place=True,
            force_tolerance=_FORCE_TOLERANCE,
            max_iterations=max_iterations,
            return_report=True,
        )
        coordinates.append(_coordinates(context)[0])
        energies.append(
            puw.get_value(
                msm.molecular_mechanics.get_potential_energy(context), to_unit="kJ/mol"
            )
        )
        reports.append(outcome["report"])
        del context
    return np.asarray(coordinates), np.asarray(energies), reports


def _staged_minimization(system, start, budgets, node_indices):
    """Restart from the structure returned by each bounded MolSysMT call."""
    context = _context(system, start)
    mechanics = msm.molecular_mechanics
    puw = enm.pyunitwizard
    initial_energy = mechanics.get_potential_energy(context)
    stages = []
    for budget in budgets:
        started = perf_counter()
        report = mechanics.potential_energy_minimization(
            context,
            in_place=True,
            max_iterations=budget,
            force_tolerance=_FORCE_TOLERANCE,
            return_report=True,
        )["report"]
        gradient = report["force_rms"]
        energy = mechanics.get_potential_energy(context)
        displacement = _coordinates(context)[0, node_indices] - start[node_indices]
        stages.append(
            {
                "iteration_budget": budget,
                "iterations": report["iterations"],
                "stop_reason": report["stop_reason"],
                "converged": report["converged"],
                "objective_gradient_rms_kj_mol_nm": None
                if gradient is None
                else float(puw.get_value(gradient, to_unit="kJ/mol/nm")),
                "potential_energy_after_projection_kj_mol": float(
                    puw.get_value(energy, to_unit="kJ/mol")
                ),
                "last_relative_constraint_error": report[
                    "last_reported_constraint_error"
                ],
                "projected_relative_constraint_error": report["final_constraint_error"],
                "nodal_rms_from_proposal_nm": float(
                    np.sqrt(np.square(displacement).sum(axis=1).mean())
                ),
                "elapsed_seconds": perf_counter() - started,
            }
        )
        if report["converged"] is True:
            break
    record("MolSysMT staged minimization", (f"molsysmt:{msm.__version__}",))
    return {
        "initial_potential_energy_kj_mol": float(
            puw.get_value(initial_energy, to_unit="kJ/mol")
        ),
        "stages": stages,
    }


def _trace_optimizer(system, start, max_iterations):
    """Observe the actual backend in an independent developer control."""
    rows = []

    class BudgetReached(Exception):
        pass

    class Trace(openmm.MinimizationReporter):
        def report(self, iteration, _positions, gradient, statistics):
            rows.append(
                {
                    "callback_index": len(rows) + 1,
                    "lbfgs_iteration": iteration,
                    "objective_gradient_rms_kj_mol_nm": float(
                        np.sqrt(np.mean(np.square(gradient)))
                    ),
                    "potential_energy_kj_mol": statistics["system energy"],
                    "constraint_penalty_energy_kj_mol": statistics["restraint energy"],
                    "constraint_penalty_strength_kj_mol_nm2": statistics[
                        "restraint strength"
                    ],
                    "max_relative_constraint_error": statistics["max constraint error"],
                }
            )
            if len(rows) == max_iterations:
                raise BudgetReached
            return False

    context = _context(system, start)
    tolerance = enm.pyunitwizard.get_value(_FORCE_TOLERANCE, to_unit="kJ/mol/nm")
    started = perf_counter()
    try:
        openmm.LocalEnergyMinimizer.minimize(
            context, tolerance=tolerance, reporter=Trace()
        )
    except BudgetReached:
        stop_reason = "callback_budget"
    else:
        stop_reason = "engine_returned"
    record(
        "OpenMM optimizer trace",
        ("lbfgs", f"openmm:{openmm.__version__}", f"molsysmt:{msm.__version__}"),
    )
    return {
        "stop_reason": stop_reason,
        "elapsed_seconds": perf_counter() - started,
        "rows": rows,
    }


def _verify_history(system, source, targets, max_iterations, stride):
    """Replay one stored endpoint with an independent OpenMM reporter."""
    start = _coordinates(targets.molecular_system)[0]
    result = enm.refine_mode_path(
        targets,
        source,
        atom_map=targets.atom_indices,
        independent=True,
        initialization="proposal",
        restraint_strength="0 kJ/mol/nm**2",
        force_tolerance=_FORCE_TOLERANCE,
        max_iterations=max_iterations,
        openmm_system=system,
        history_stride=stride,
    )
    with TemporaryDirectory() as directory:
        archive = Path(directory) / "refinement.npz"
        result.save(archive)
        reopened = enm.RefinedModePath.load(archive)
    [report] = reopened.parameters["minimization_reports"]
    history = report["optimizer_history"]
    native = _trace_optimizer(system, start, max_iterations)
    trace = native["rows"]
    if not trace:
        raise AssertionError("The reference minimization produced no observations")
    expected_stop = (
        "iteration_budget"
        if native["stop_reason"] == "callback_budget"
        else "engine_returned"
    )
    np.testing.assert_equal(report["stop_reason"], expected_stop)
    np.testing.assert_equal(report["iterations"], len(trace))
    rows = history["rows"]
    indices = np.array([row["callback"] - 1 for row in rows])
    np.testing.assert_equal(indices[-1], len(trace) - 1)
    np.testing.assert_equal(history["stride"], stride)
    np.testing.assert_equal(history["omitted_callbacks"], len(trace) - len(rows))
    strength = [row["constraint_penalty_strength_kj_mol_nm2"] for row in trace]
    starts = np.r_[True, np.diff(strength) != 0]
    phases = starts.cumsum() - 1
    np.testing.assert_array_equal([row["phase_start"] for row in rows], starts[indices])
    np.testing.assert_array_equal(
        [row["penalty_phase"] for row in rows], phases[indices]
    )
    np.testing.assert_array_equal(
        [row["local_iteration"] for row in rows],
        [trace[i]["lbfgs_iteration"] for i in indices],
    )
    requested = starts.copy()
    requested[::stride] = True
    requested[-1] = True
    expected_count = min(int(requested.sum()), history["max_records"])
    np.testing.assert_equal(len(rows), expected_count)
    np.testing.assert_equal(
        history["truncated_by_limit"], bool(requested.sum() > expected_count)
    )
    np.testing.assert_equal(bool(requested[indices].all()), True)
    if starts.sum() < history["max_records"]:
        np.testing.assert_array_equal(indices[starts[indices]], np.flatnonzero(starts))

    differences = {}
    for name, reference in (
        ("objective_gradient_rms", "objective_gradient_rms_kj_mol_nm"),
        ("potential_energy", "potential_energy_kj_mol"),
        ("penalty_energy", "constraint_penalty_energy_kj_mol"),
        ("penalty_strength", "constraint_penalty_strength_kj_mol_nm2"),
        ("max_relative_constraint_error", "max_relative_constraint_error"),
    ):
        actual = np.array([row[name] for row in rows])
        expected = np.array([trace[i][reference] for i in indices])
        np.testing.assert_allclose(
            actual, expected, atol=1e-12, rtol=1e-12, equal_nan=False
        )
        differences[reference] = float(np.max(np.abs(actual - expected)))
    return {
        "stride": stride,
        "callbacks": len(trace),
        "retained": len(rows),
        "truncated_by_limit": history["truncated_by_limit"],
        "phase_start_callbacks": (np.flatnonzero(starts) + 1).tolist(),
        "maximum_absolute_errors": differences,
        "last_objective_gradient_rms_kj_mol_nm": report["force_rms"]["value"],
        "stop_reason": report["stop_reason"],
        "converged": bool(reopened.converged[0]),
        "last_relative_constraint_error": report["last_reported_constraint_error"],
        "projected_relative_constraint_error": report["final_constraint_error"],
    }


def compare(
    *,
    case="181l",
    modes=(0, 2),
    max_iterations=_MAX_ITERATIONS,
    positive_endpoint=False,
    shared_start=False,
    trace_optimizer=False,
    verify_history=None,
    stage_iterations=None,
    reference_proposal=False,
):
    if verify_history is not None:
        if reference_proposal or verify_history < 1:
            raise ValueError(
                "History verification requires a positive stride on the stored proposal"
            )
        positive_endpoint = shared_start = True
    system_name, filename, selection = _CASES[case]
    fixture = msm.systems[system_name][filename]
    source = msm.convert(fixture, selection=selection)
    model = enm.AnisotropicNetworkModel(source, cutoff="8 angstrom", pbc=False)
    atoms = _reference_atoms(source)
    alpha = atoms.select("calpha")
    np.testing.assert_array_equal(alpha.getIndices(), model.atom_indices)
    am = prody.ANM()
    am.buildHessian(alpha, cutoff=8.0)
    n_modes = max(modes) + 1
    am.calcModes(n_modes=n_modes)
    vals = am.getEigvals()
    vectors = am.getEigvecs()
    matched = model.get_modes()[:n_modes].reshape(n_modes, -1)
    overlap = np.sum(matched * vectors.T, axis=1)
    np.testing.assert_allclose(vals, model.get_eigenvalues()[:n_modes], rtol=1e-10)
    np.testing.assert_allclose(np.abs(overlap), 1, rtol=0, atol=1e-10)
    am.setEigens(vectors * np.sign(overlap), vals)
    extended, extended_atoms = prody.extendModel(am, alpha, atoms)
    mapped = extended_atoms.getIndices()
    groups = np.asarray(msm.get(source, element="atom", group_index=True))
    expected = np.flatnonzero(np.isin(groups, groups[model.atom_indices]))
    np.testing.assert_array_equal(mapped, expected)

    # Match the runANMD force-field resources and constraints on bonds to hydrogen.
    topology = msm.convert(source, to_form="openmm.Topology")
    resources = ["amber99sbildn.xml", "amber99_obc.xml"]
    system = app.ForceField(*resources).createSystem(
        topology,
        nonbondedMethod=app.NoCutoff,
        nonbondedCutoff=1 * unit.nanometer,
        constraints=app.HBonds,
    )
    results = []
    for index in modes:
        rmsd = 0.2 * np.sqrt(vals[0] / vals[index])
        reference = prody.traverseMode(
            extended[index], extended_atoms, rmsd=rmsd, n_steps=1
        )
        proposals = np.repeat(_coordinates(source), 3, axis=0)
        proposals[:, mapped] = 0.1 * reference.getCoordsets()
        extended_norm = np.linalg.norm(extended[index].getArray())
        nodal_rmsd = (
            (rmsd + 0.000004)
            * np.sqrt(extended_atoms.numAtoms() / model.n_nodes)
            / extended_norm
        )
        puw = enm.pyunitwizard
        if positive_endpoint:
            proposals = proposals[-1:]
            targets = enm.sample_modes(
                model,
                index,
                coefficients=puw.quantity([[nodal_rmsd]], "angstrom"),
                reconstruction="residue",
            )
        else:
            targets = enm.traverse_modes(
                model,
                index,
                amplitude=puw.quantity(nodal_rmsd, "angstrom"),
                reconstruction="residue",
                steps_per_direction=1,
            )
        geometry = _coordinates(targets.molecular_system)
        np.testing.assert_allclose(geometry, proposals, rtol=0, atol=1e-12)
        diagnostic_start = proposals[0] if reference_proposal else geometry[0]
        if verify_history is not None:
            results.append(
                {
                    "mode_index": index,
                    "nodal_endpoint_rms_angstrom": float(nodal_rmsd),
                    "optimizer_history_comparison": _verify_history(
                        system, source, targets, max_iterations, verify_history
                    ),
                }
            )
            continue
        if stage_iterations is not None:
            results.append(
                {
                    "mode_index": index,
                    "nodal_endpoint_rms_angstrom": float(nodal_rmsd),
                    "staged_minimization": _staged_minimization(
                        system, diagnostic_start, stage_iterations, model.atom_indices
                    ),
                }
            )
            continue
        if trace_optimizer:
            results.append(
                {
                    "mode_index": index,
                    "nodal_endpoint_rms_angstrom": float(nodal_rmsd),
                    "optimizer_trace": _trace_optimizer(
                        system, diagnostic_start, max_iterations
                    ),
                }
            )
            continue
        start = perf_counter()
        result = enm.refine_mode_path(
            targets,
            source,
            atom_map=targets.atom_indices,
            independent=True,
            initialization="proposal" if shared_start else "residue",
            restraint_strength="0 kJ/mol/nm**2",
            force_tolerance=_FORCE_TOLERANCE,
            max_iterations=max_iterations,
            openmm_system=system,
        )
        elastnetmt_seconds = perf_counter() - start
        start = perf_counter()
        reference_start = geometry if shared_start else proposals
        minimized, energies, reports = _reference_minima(
            system, reference_start, max_iterations
        )
        reference_seconds = perf_counter() - start
        actual = _coordinates(result.molecular_system)
        actual_energy = enm.pyunitwizard.get_value(
            result.force_field_energy, to_unit="kJ/mol"
        )
        reference_converged = [row["converged"] is True for row in reports]
        actual_reports = result.parameters["minimization_reports"]
        results.append(
            {
                "mode_index": index,
                "all_atom_endpoint_rms_angstrom": float(rmsd + 0.000004),
                "nodal_endpoint_rms_angstrom": float(nodal_rmsd),
                "proposal_max_abs_error_nm": float(
                    np.max(np.abs(geometry - proposals))
                ),
                "minimized_max_abs_error_nm": float(np.max(np.abs(actual - minimized))),
                "minimized_nodal_rms_error_nm": np.sqrt(
                    np.square((actual - minimized)[:, model.atom_indices])
                    .sum(axis=2)
                    .mean(axis=1)
                ).tolist(),
                "max_abs_energy_error_kj_mol": float(
                    np.max(np.abs(actual_energy - energies))
                ),
                "reference_potential_energy_kj_mol": energies.tolist(),
                "converged": result.converged.tolist(),
                "reference_converged": reference_converged,
                "minimization_agrees": bool(
                    np.allclose(actual, minimized, rtol=0, atol=2e-6)
                    and np.allclose(actual_energy, energies, rtol=0, atol=2e-3)
                    and np.array_equal(result.converged, reference_converged)
                ),
                "stop_reasons": [row["stop_reason"] for row in reports],
                "iterations": [row["iterations"] for row in reports],
                "elastnetmt_iterations": [row["iterations"] for row in actual_reports],
                "elastnetmt_stop_reasons": [
                    row["stop_reason"] for row in actual_reports
                ],
                "objective_gradient_rms_kj_mol_nm": [
                    None
                    if row["force_rms"] is None
                    else float(puw.get_value(row["force_rms"], to_unit="kJ/mol/nm"))
                    for row in reports
                ],
                "elastnetmt_minimization_seconds": elastnetmt_seconds,
                "elastnetmt_objective_gradient_rms_kj_mol_nm": [
                    None if row["force_rms"] is None else row["force_rms"]["value"]
                    for row in actual_reports
                ],
                "reference_minimization_seconds": reference_seconds,
                "max_relative_constraint_error": max(
                    row["final_constraint_error"] for row in reports
                ),
                "reference_last_reported_constraint_errors": [
                    row["last_reported_constraint_error"] for row in reports
                ],
            }
        )
    return {
        "case": case,
        "fixture_sha256": hashlib.sha256(Path(fixture).read_bytes()).hexdigest(),
        "n_atoms": atoms.numAtoms(),
        "n_extended_atoms": extended_atoms.numAtoms(),
        "n_nodes": model.n_nodes,
        "n_constraints": system.getNumConstraints(),
        "max_iterations": sum(stage_iterations)
        if stage_iterations is not None
        else max_iterations,
        "positive_endpoint_only": positive_endpoint,
        "shared_minimization_start": shared_start,
        **(
            {"diagnostic_start": "prody" if reference_proposal else "elastnetmt"}
            if trace_optimizer
            or stage_iterations is not None
            or verify_history is not None
            else {}
        ),
        "force_field_resources": resources,
        "force_tolerance": _FORCE_TOLERANCE,
        "molsysmt_version": msm.__version__,
        "openmm_version": openmm.__version__,
        "prody_commit": _PRODY_COMMIT,
        "modes": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=_CASES, default="181l")
    parser.add_argument("--mode", type=int, action="append", choices=(0, 2))
    parser.add_argument(
        "--max-iterations",
        type=int,
        help=f"Iteration budget, default {_MAX_ITERATIONS}",
    )
    parser.add_argument("--positive-endpoint", action="store_true")
    diagnosis = parser.add_mutually_exclusive_group()
    diagnosis.add_argument(
        "--trace-optimizer",
        action="store_true",
        help="Observe the OpenMM optimizer for one positive endpoint",
    )
    diagnosis.add_argument(
        "--verify-history",
        type=int,
        metavar="STRIDE",
        help="Compare an archived history with native OpenMM on one stored positive endpoint",
    )
    diagnosis.add_argument(
        "--stage-iterations",
        type=int,
        nargs="+",
        help="Restart the bounded MolSysMT minimization using each listed budget",
    )
    parser.add_argument(
        "--shared-start",
        action="store_true",
        help="Use the exact stored proposal in both minimizations",
    )
    parser.add_argument(
        "--reference-proposal",
        action="store_true",
        help="Use the independently reconstructed ProDy proposal for an optimizer diagnostic",
    )
    args = parser.parse_args()
    if args.max_iterations is not None and args.max_iterations < 1:
        parser.error("--max-iterations must be positive")
    if args.stage_iterations is not None:
        if min(args.stage_iterations) < 1:
            parser.error("--stage-iterations requires positive budgets")
        if args.max_iterations is not None:
            parser.error("--stage-iterations supplies the iteration budgets")
    if args.verify_history is not None:
        if args.verify_history < 1 or args.reference_proposal:
            parser.error(
                "--verify-history requires a positive stride and the stored endpoint"
            )
    single_proposal = (
        args.trace_optimizer
        or args.stage_iterations is not None
        or args.verify_history is not None
    )
    if args.reference_proposal and not single_proposal:
        parser.error("--reference-proposal requires an optimizer diagnostic")
    if single_proposal and (args.shared_start or len(args.mode or []) > 1):
        parser.error("An optimizer diagnostic operates on one stored proposal")
    modes = args.mode or ((0,) if single_proposal else (0, 2))
    commit = subprocess.run(
        ["git", "-C", str(Path(prody.__file__).resolve().parent), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if commit != _PRODY_COMMIT:
        raise ValueError(f"Load ProDy from the reference checkout at {_PRODY_COMMIT}")
    with (
        ackredit.capture(f"{args.case} matched ANMD stages") as provenance,
        enm.attribution(),
    ):
        report = compare(
            case=args.case,
            modes=modes,
            max_iterations=args.max_iterations or _MAX_ITERATIONS,
            positive_endpoint=args.positive_endpoint or single_proposal,
            shared_start=args.shared_start,
            trace_optimizer=args.trace_optimizer,
            verify_history=args.verify_history,
            stage_iterations=args.stage_iterations,
            reference_proposal=args.reference_proposal,
        )
        record("ANMD stage reference", ("anmd", "anmd_reference"))
        with ackredit.scope("Executed ProDy proposal stages"):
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
    report["ackredit"] = provenance.attribution.to_dict()
    print(json.dumps(report, indent=2))
    if single_proposal:
        return 0
    return 0 if all(mode["minimization_agrees"] for mode in report["modes"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
