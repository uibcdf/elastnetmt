"""Independent OpenMM controls shared by the ANMD and ClustENMD replays."""

from time import perf_counter

import molsysmt as msm
import numpy as np
import openmm

import elastnetmt as enm
from elastnetmt._ackredit import record


def trace_context(context, max_iterations, force_tolerance, *, retain_endpoint=False):
    """Trace OpenMM L-BFGS at every callback on a prepared live context.

    The callback budget spans all penalty phases. A budget stop interrupts
    the native call before its final projection. Only natural returns allow
    direct endpoint comparisons. Optionally retain up to two final raw
    observations in nm. A zero-callback return has no such positions.
    """
    if type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("A native trace requires a positive callback budget")
    rows = []

    class BudgetReached(Exception):
        pass

    class Trace(openmm.MinimizationReporter):
        def report(self, iteration, positions, gradient, statistics):
            if retain_endpoint:
                self.previous = getattr(self, "endpoint", None)
                self.endpoint = np.asarray(positions).reshape(-1, 3).copy()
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

    reporter = Trace()
    tolerance = enm.pyunitwizard.get_value(force_tolerance, to_unit="kJ/mol/nm")
    started = perf_counter()
    try:
        openmm.LocalEnergyMinimizer.minimize(
            context, tolerance=tolerance, reporter=reporter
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
        **(
            {"endpoint_nm": reporter.endpoint, "previous_nm": reporter.previous}
            if retain_endpoint and rows
            else {}
        ),
    }


def compare_history(report, native, stride):
    """Match the retained MolSysMT observations to a full native trace."""
    history = report["optimizer_history"]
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
    if not rows:
        raise AssertionError("The provider history has no retained observations")
    indices = np.array([row["callback"] - 1 for row in rows])
    if indices[0] < 0 or np.any(np.diff(indices) <= 0):
        raise AssertionError(
            "Retained callback indices must be positive and increasing"
        )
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
    np.testing.assert_equal(report["force_rms"]["unit"], "kJ/mol/nm")
    np.testing.assert_allclose(
        [report["force_rms"]["value"], report["last_reported_constraint_error"]],
        [
            trace[-1]["objective_gradient_rms_kj_mol_nm"],
            trace[-1]["max_relative_constraint_error"],
        ],
        atol=1e-12,
        rtol=1e-12,
        equal_nan=False,
    )
    return {
        "stride": stride,
        "callbacks": len(trace),
        "retained": len(rows),
        "truncated_by_limit": history["truncated_by_limit"],
        "phase_start_callbacks": (np.flatnonzero(starts) + 1).tolist(),
        "maximum_absolute_errors": differences,
        "last_objective_gradient_rms_kj_mol_nm": report["force_rms"]["value"],
        "stop_reason": report["stop_reason"],
        "converged": report["converged"],
        "last_relative_constraint_error": report["last_reported_constraint_error"],
        "projected_relative_constraint_error": report["final_constraint_error"],
    }
