"""MolSysMT mechanics and compatibility with earlier provider revisions."""

import hashlib
from inspect import signature

import molsysmt as msm

from .._pyunitwizard import puw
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
