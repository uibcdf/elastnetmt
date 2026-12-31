"""MolSysMT mechanics and compatibility with earlier provider revisions."""

import hashlib
from inspect import signature

import molsysmt as msm

from .._pyunitwizard import puw
from .arguments import invalid
from .smonitor import InternalAlgorithmError


def _run_steps():
    return getattr(getattr(msm, "molecular_dynamics", None), "run_steps", None)


def integration_route():
    """Identify the operation used for positive integration blocks."""
    if _run_steps() is not None:
        return "molsysmt.molecular_dynamics.run_steps"
    return "openmm.Integrator.step"


def integration_endpoint(context, steps, *, temperature=None, velocity_seed=None):
    """Advance once and return positions, velocities and potential/kinetic energy.

    Units are nm, nm/ps and kJ/mol. Only an initial block sets velocities.
    The initial observation of an unequilibrated path has zero steps.
    """
    advance = _run_steps()
    if steps and advance is not None:
        options = {}
        if temperature is not None:
            options.update(
                temperature=puw.quantity(temperature, "kelvin"),
                random_seed=velocity_seed,
            )
        # A failed call may already have advanced the live context. Never retry it.
        result = advance(context, int(steps), **options)
        report = result["report"]
        if report["steps_completed"] != steps:
            raise InternalAlgorithmError(
                code="ENM-E031",
                extra={"completed": report["steps_completed"], "requested": steps},
            )
        xyz, velocities = msm.get(
            result["structures"], coordinates=True, velocities=True
        )
        return (
            puw.get_value(xyz, to_unit="nm")[0],
            puw.get_value(velocities, to_unit="nm/ps")[0],
            report["potential_energy_kj_per_mol"],
            report["kinetic_energy_kj_per_mol"],
        )

    if temperature is not None:
        context.setVelocitiesToTemperature(temperature, velocity_seed)
    if steps:
        context.getIntegrator().step(int(steps))
    state = context.getState(getPositions=True, getVelocities=True, getEnergy=True)
    return (
        puw.get_value(state.getPositions(asNumpy=True), to_unit="nm"),
        puw.get_value(state.getVelocities(asNumpy=True), to_unit="nm/ps"),
        puw.get_value(state.getPotentialEnergy(), to_unit="kJ/mol"),
        puw.get_value(state.getKineticEnergy(), to_unit="kJ/mol"),
    )


def _group_query():
    get_energy = msm.molecular_mechanics.get_potential_energy
    if "force_groups" in signature(get_energy).parameters:
        return get_energy
    return None


def force_group_route():
    """Identify the operation used for restraint energies."""
    if _group_query() is not None:
        return "molsysmt.molecular_mechanics.get_potential_energy"
    return "openmm.Context.getState"


def force_group_energy(context, group):
    """Read one isolated force group in kJ/mol."""
    query = _group_query()
    if query is not None:
        energy = query(context, force_groups=[group])
    else:
        energy = context.getState(getEnergy=True, groups={group}).getPotentialEnergy()
    return float(puw.get_value(energy, to_unit="kJ/mol"))


def mechanical_fingerprint(system):
    from openmm import XmlSerializer

    return hashlib.sha256(XmlSerializer.serialize(system).encode("utf-8")).hexdigest()


def minimization_report_record(report):
    """Copy a provider report and encode its force quantities with units."""
    report = dict(report)
    for name in ("force_tolerance", "force_rms"):
        value = report[name]
        if value is not None:
            report[name] = {
                "value": float(puw.get_value(value, to_unit="kJ/mol/nm")),
                "unit": "kJ/mol/nm",
            }
    return report


def _nonnegative(value):
    return type(value) in (int, float) and 0 <= value < float("inf")


def _force_value(quantity):
    if (
        not isinstance(quantity, dict)
        or quantity.get("unit") != "kJ/mol/nm"
        or not _nonnegative(quantity.get("value"))
    ):
        invalid("path", "a finite nonnegative minimization force in kJ/mol/nm")
    return quantity["value"]


def check_minimization_stop(report, budget):
    """Check the stop recorded by a full report or a compact force-only record."""
    if (
        not isinstance(report, dict)
        or type(budget) is not int
        or budget < 1
        or type(report.get("iterations")) is not int
        or not 0 <= report["iterations"] <= budget
        or report.get("stop_reason")
        != ("iteration_budget" if report["iterations"] == budget else "engine_returned")
    ):
        invalid(
            "path", "minimization stops consistent with the shared iteration budget"
        )


def check_minimization_report(report, *, budget, tolerance, constrained):
    """Validate one archived MolSysMT OpenMM attempt against its remaining budget."""
    check_minimization_stop(report, budget)
    measure = (
        "last_objective_gradient_rms_including_constraint_penalties"
        if constrained
        else "final_physical_force_rms"
    )
    threshold = _force_value(tolerance)
    if (
        report.get("schema") != "molsysmt.energy_minimization@1"
        or type(report.get("max_iterations")) is not int
        or report["max_iterations"] != budget
        or threshold <= 0
        or _force_value(report.get("force_tolerance")) != threshold
        or report.get("force_measure") != measure
        or "force_rms" not in report
        or "converged" not in report
    ):
        invalid("path", "a minimization report matching the recorded force settings")
    if constrained:
        if not _nonnegative(report.get("final_constraint_error")):
            invalid("path", "a finite relative error after constraint projection")
        if not report["iterations"]:
            # No callback means there is no measurement of the penalized objective.
            if any(
                report.get(key) is not None
                for key in ("last_reported_constraint_error", "force_rms", "converged")
            ):
                invalid(
                    "path", "an unmeasured constrained minimization at zero callbacks"
                )
            return
        if not _nonnegative(report.get("last_reported_constraint_error")):
            invalid("path", "a finite relative constraint error at the last callback")
    force = _force_value(report["force_rms"])
    if type(report["converged"]) is not bool or (
        report["converged"] and force > threshold
    ):
        invalid("path", "a minimization status consistent with the measured force RMS")
