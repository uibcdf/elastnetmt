"""Dynamics guided by prescribed and adaptive elastic-network paths."""

from copy import deepcopy
from dataclasses import dataclass
from itertools import pairwise

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from smonitor import signal

from ._ackredit import record
from ._private.arguments import invalid, mechanical_quantity
from ._pyunitwizard import puw
from .dynamics import ConformationalPath
from .refinement import (
    RefinedModePath,
    _attach_restraint,
    _mapped_atoms,
    _mechanical_fingerprint,
    _set_restraint_centers,
)
from .sampling import (
    ModeSamples,
    _chemical_states,
    _coordinates_nm,
    _path_target_coordinates,
    _read_mapped_path,
    _source_atom_indices,
    _target_atom_axes,
    _target_coordinates,
    _write_mapped_path,
)

_SCHEMA = "elastnetmt.guided_mode_path@1"
_CARTESIAN_SCHEMA = "elastnetmt.guided_cartesian_path@1"
_AXES = ("atom_map", "integration_steps", "stages")
_CARTESIAN_UNITS = {
    "target_rms_error": "nm",
    "force_field_energy": "kJ/mol",
    "restraint_energy": "kJ/mol",
    "kinetic_energy": "kJ/mol",
}
_UNITS = {**_CARTESIAN_UNITS, "coefficients": "nm", "realized_coefficients": "nm"}
_SCHEMAS = {
    _SCHEMA: (_UNITS, ModeSamples),
    _CARTESIAN_SCHEMA: (_CARTESIAN_UNITS, ConformationalPath),
}


@dataclass(frozen=True)
class GuidedModePath:
    """Timed MolSysMT structures, instantaneous restraint targets and diagnostics.

    The coefficient fields describe prescribed fixed-basis traversals. They
    are None for adaptive paths, which report Cartesian errors to their centers.
    """

    molecular_system: object
    targets: ModeSamples | ConformationalPath
    atom_map: np.ndarray
    integration_steps: np.ndarray
    stages: np.ndarray
    coefficients: object | None
    realized_coefficients: object | None
    target_rms_error: object
    force_field_energy: object
    restraint_energy: object
    kinetic_energy: object
    parameters: dict
    attribution: dict

    def __post_init__(self):
        for name in _AXES:
            axis = getattr(self, name).copy()
            axis.flags.writeable = False
            object.__setattr__(self, name, axis)

    @property
    def structure_indices(self):
        return np.arange(len(self.integration_steps))

    @property
    def node_indices_on_output(self):
        _, nodes = _target_atom_axes(self.targets)
        return self.atom_map[nodes]

    @property
    def source_atom_indices(self):
        return _source_atom_indices(self.molecular_system, self.targets, self.atom_map)

    @property
    def time(self):
        """Times relative to the end of initial equilibration."""
        return msm.get(self.molecular_system, time=True)

    @property
    def target_coordinates(self):
        """Cartesian restraint centers in the declared node and structure order."""
        if isinstance(self.targets, ConformationalPath):
            centers = _adaptive_schedule(
                self.targets, self.parameters, self.integration_steps, self.stages
            )
            return puw.quantity(centers, "nm")
        coefficients = puw.get_value(self.coefficients, to_unit="nm")
        return puw.quantity(_target_coordinates(self.targets, coefficients), "nm")

    def save(self, path):
        """Save the native structures, interpolation schedule and measurements."""
        schema = (
            _CARTESIAN_SCHEMA
            if isinstance(self.targets, ConformationalPath)
            else _SCHEMA
        )
        units, _ = _SCHEMAS[schema]
        arrays = {name: getattr(self, name) for name in _AXES}
        arrays.update(
            {
                name: puw.get_value(getattr(self, name), to_unit=unit)
                for name, unit in units.items()
            }
        )
        _check_result(self.molecular_system, self.targets, arrays, self.parameters)
        _write_mapped_path(path, self, schema, units, arrays)

    @classmethod
    def load(cls, path):
        """Reopen a guided path without invoking OpenMM."""
        molecular_system, targets, arrays, metadata = _read_mapped_path(
            path, _AXES, _SCHEMAS
        )
        _check_result(molecular_system, targets, arrays, metadata["parameters"])
        return cls(
            molecular_system,
            targets,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
            **{name: arrays[name] for name in _AXES},
            **{
                name: puw.quantity(arrays[name], unit) if name in arrays else None
                for name, unit in _UNITS.items()
            },
        )


def _check_result(system, targets, arrays, parameters):
    steps = arrays["integration_steps"]
    stages = arrays["stages"]
    xyz = _coordinates_nm(system)
    if (
        steps.ndim != 1
        or not len(steps)
        or steps.dtype.kind not in "iu"
        or steps[0] != 0
        or np.any(steps[1:] <= steps[:-1])
        or stages.shape != steps.shape
        or stages.dtype.kind != "U"
        or stages[0] != "initial"
        or not set(stages[1:]).issubset({"pull", "hold", "release"})
        or xyz.ndim != 3
        or xyz.shape[0] != len(steps)
        or xyz.shape[2] != 3
        or not np.isfinite(xyz).all()
    ):
        invalid("path", "finite guided structures on an ordered integration step axis")
    mapping = _mapped_atoms(targets, arrays["atom_map"], xyz.shape[1])
    step = parameters.get("time_step")
    if (
        not isinstance(step, dict)
        or step.get("unit") != "ps"
        or type(step.get("value")) not in (int, float)
        or not np.isfinite(step["value"])
        or step["value"] <= 0
    ):
        invalid("path", "a positive integration time step in picoseconds")
    time, velocities = msm.get(system, time=True, velocities=True)
    if (
        time is None
        or velocities is None
        or np.shape(puw.get_value(time, to_unit="ps")) != steps.shape
        or np.shape(puw.get_value(velocities, to_unit="nm/ps")) != xyz.shape
        or not np.isfinite(puw.get_value(velocities, to_unit="nm/ps")).all()
        or not np.allclose(
            puw.get_value(time, to_unit="ps"),
            steps * step["value"],
            rtol=1e-12,
            atol=0,
        )
        or _chemical_states(system, len(steps))
        != [parameters.get("chemical_state_index")] * len(steps)
    ):
        invalid(
            "path", "timed structures with velocities and the recorded chemical state"
        )
    adaptive = isinstance(targets, ConformationalPath)
    for name in _CARTESIAN_UNITS if adaptive else _UNITS:
        values = arrays[name]
        shape = (
            (len(steps), len(targets.mode_indices))
            if name.endswith("coefficients")
            else steps.shape
        )
        if (
            values.shape != shape
            or values.dtype.kind not in "iuf"
            or not np.isfinite(values).all()
        ):
            invalid("path", "finite guided measurements on the structure and mode axes")
    if adaptive:
        centers = _adaptive_schedule(targets, parameters, steps, stages)
        squared_distance = np.sum((xyz[:, mapping] - centers) ** 2, axis=(1, 2))
        strength = parameters.get("restraint_strength")
        if (
            not isinstance(strength, dict)
            or strength.get("unit") != "kJ/mol/nm**2"
            or type(strength.get("value")) not in (int, float)
            or not 0 <= strength["value"] < float("inf")
        ):
            invalid("path", "a nonnegative guided restraint strength in kJ/mol/nm**2")
        bias = np.where(
            stages == "release", 0.0, 0.5 * strength["value"] * squared_distance
        )
        if not np.allclose(
            arrays["target_rms_error"],
            np.sqrt(squared_distance / len(mapping)),
            rtol=1e-10,
            atol=1e-12,
        ) or not np.allclose(arrays["restraint_energy"], bias, rtol=1e-7, atol=1e-8):
            invalid(
                "path",
                "guided errors and restraint energies consistent with the Cartesian centers",
            )


def _intervals(length, stride):
    """Split an integration interval, retaining its exact terminal step."""
    for start in range(0, length, stride):
        stop = min(start + stride, length)
        yield stop - start, stop


def _schedule(knots, steps, stride, hold, release):
    yield 0, "initial", knots[0]
    for start, stop in pairwise(knots):
        for count, progress in _intervals(steps, stride):
            target = (
                stop
                if progress == steps
                else start + (stop - start) * (progress / steps)
            )
            yield count, "pull", target
    for stage, length in (("hold", hold), ("release", release)):
        for count, _ in _intervals(length, stride):
            yield count, stage, knots[-1]


def _schedule_size(intervals, steps, stride, hold, release):
    return 1 + sum(
        repetitions * ((length + stride - 1) // stride)
        for repetitions, length in ((intervals, steps), (1, hold), (1, release))
    )


def _adaptive_schedule(targets, parameters, steps, stages):
    knots = _path_target_coordinates(targets)
    reverse = parameters.get("reverse")
    interval, stride, hold, release = (
        parameters.get(name)
        for name in (
            "steps_per_interval",
            "steps_per_update",
            "hold_steps",
            "release_steps",
        )
    )
    if (
        type(reverse) is not bool
        or any(type(value) is not int for value in (interval, stride, hold, release))
        or min(interval, stride) < 1
        or min(hold, release) < 0
        or _schedule_size(len(knots) - 1, interval, stride, hold, release) != len(steps)
        or (len(knots) - 1) * interval + hold + release != int(steps[-1])
        or parameters.get("source_structure_index")
        != (len(knots) - 1 if reverse else 0)
    ):
        invalid(
            "path",
            "a guided schedule consistent with the adaptive path and its time axis",
        )
    increments, expected_stages, centers = zip(
        *_schedule(knots[::-1] if reverse else knots, interval, stride, hold, release),
        strict=True,
    )
    if not np.array_equal(
        steps, np.cumsum(increments, dtype=np.int64)
    ) or not np.array_equal(stages, expected_stages):
        invalid(
            "path", "the integration increments and stages of the adaptive schedule"
        )
    return np.asarray(centers)


def _model_for_path(template, refined_path, supplied):
    import openmm

    parameters = refined_path.parameters
    expected = parameters.get("openmm_system_sha256")
    if expected is None and supplied is None:
        return msm.convert(
            template,
            to_form="openmm.System",
            forcefield=parameters["forcefield"],
            implicit_solvent=parameters["implicit_solvent"],
            constraints="none",
            non_bonded_method="no cutoff",
        )
    if (
        expected is None
        or not isinstance(supplied, openmm.System)
        or _mechanical_fingerprint(supplied) != expected
    ):
        invalid("openmm_system", "the exact mechanical model used to refine the path")
    return msm.copy(supplied)


def _observe(context, restraint):
    state = context.getState(getPositions=True, getVelocities=True, getEnergy=True)
    coordinates = puw.get_value(state.getPositions(asNumpy=True), to_unit="nm")
    velocities = puw.get_value(state.getVelocities(asNumpy=True), to_unit="nm/ps")
    potential = puw.get_value(state.getPotentialEnergy(), to_unit="kJ/mol")
    kinetic = puw.get_value(state.getKineticEnergy(), to_unit="kJ/mol")
    group = restraint[0].getForceGroup()
    bias = context.getState(getEnergy=True, groups={group}).getPotentialEnergy()
    bias = puw.get_value(bias, to_unit="kJ/mol")
    if not (
        np.isfinite(coordinates).all()
        and np.isfinite(velocities).all()
        and np.isfinite([potential, kinetic, bias]).all()
    ):
        invalid("refined_path", "finite integrated positions, velocities and energies")
    return coordinates, velocities, (potential - bias, bias, kinetic)


@signal(tags=["enm", "sampling", "dynamics"])
@arg_digest()
@dep_digest("openmm")
def drive_mode_path(
    refined_path,
    *,
    steps_per_interval,
    steps_per_update=10,
    temperature="300 kelvin",
    friction="1/ps",
    time_step="1 femtosecond",
    equilibration_steps=0,
    hold_steps=0,
    release_steps=0,
    restraint_strength=None,
    reverse=False,
    seed=0,
    max_structures=256,
    openmm_system=None,
    platform="CPU",
    skip_digestion=False,
):
    """Integrate Langevin dynamics along a refined path of Cartesian ANM targets.

    Start at the first endpoint, or at the last with ``reverse=True``.
    The chosen endpoint must have converged during refinement.
    Equilibration holds the starting centers fixed. The saved path begins
    after equilibration, at time zero. At each update, advance the centers
    linearly toward the next knot and integrate with the new centers held
    for the next block of steps. The centers and measured coordinates of
    each saved structure refer to the end of that block.

    For adaptive ANM, the knots are the saved Cartesian node coordinates
    of the geometric path. For fixed-basis traversals, the schedule instead
    interpolates coefficients before reconstructing the restraint centers.

    Optionally hold the terminal centers, then release the bias and continue
    from the same coordinates and velocities. Each phase has a declared
    integer number of integration steps. Repeatability is local to the engine
    and platform. For a separately parameterized model, supply the same
    ``openmm_system`` used by `refine_mode_path`.
    """
    import openmm
    from molsysmt.native import Structures

    if not isinstance(refined_path, RefinedModePath):
        invalid("refined_path", "a RefinedModePath result")
    if seed > 2**31 - 3:
        invalid("seed", "a value allowing two distinct positive OpenMM random seeds")
    temperature = mechanical_quantity(temperature, "temperature", "kelvin")
    parameters = refined_path.parameters
    if restraint_strength is None:
        restraint_strength = parameters["restraint_strength"]["value"]
    targets = refined_path.targets
    adaptive = isinstance(targets, ConformationalPath)
    knots = _path_target_coordinates(targets) if adaptive else targets.coefficients_nm
    if reverse:
        knots = knots[::-1]
    start_index = len(knots) - 1 if reverse else 0
    if not refined_path.converged[start_index]:
        invalid("refined_path", "a converged starting endpoint")
    n_structures = _schedule_size(
        len(knots) - 1, steps_per_interval, steps_per_update, hold_steps, release_steps
    )
    if n_structures > max_structures:
        invalid(
            "max_structures",
            f"at least {n_structures} for the proposed integration schedule",
        )
    total_steps = (len(knots) - 1) * steps_per_interval + hold_steps + release_steps
    if total_steps > np.iinfo(np.int64).max:
        invalid(
            "steps_per_interval",
            "a schedule representable on the integration step axis",
        )
    if max(steps_per_update, equilibration_steps) > 2**31 - 1:
        invalid(
            "steps_per_update",
            "integration blocks and equilibration fitting an OpenMM step count",
        )
    increments, stages, scheduled = zip(
        *_schedule(
            knots, steps_per_interval, steps_per_update, hold_steps, release_steps
        ),
        strict=True,
    )
    steps = np.cumsum(increments, dtype=np.int64)
    scheduled = np.asarray(scheduled)
    nodes = refined_path.node_indices_on_output
    centers = scheduled if adaptive else _target_coordinates(targets, scheduled)
    if not np.isfinite(centers).all() or not np.isfinite(steps * time_step).all():
        invalid("refined_path", "finite restraint centers and integration times")

    template = msm.extract(refined_path.molecular_system, structure_indices=start_index)
    state = _chemical_states(template, 1)[0]
    if (
        state != parameters["chemical_state_index"]
        or msm.get(template, reference_chemical_state_index=True)
        != parameters["mechanics_chemical_state_index"]
    ):
        invalid("refined_path", "the chemical state used in the source refinement")
    initial = _coordinates_nm(template)
    model = _model_for_path(template, refined_path, openmm_system)
    context = msm.convert(
        model,
        to_form="openmm.Context",
        platform=platform,
        temperature=puw.quantity(temperature, "kelvin"),
        friction=puw.quantity(friction, "1/ps"),
        time_step=puw.quantity(time_step, "ps"),
    )
    integrator = context.getIntegrator()
    integrator.setRandomNumberSeed(seed + 1)
    restraint = _attach_restraint(
        context, template, nodes, restraint_strength, preserve_state=False
    )
    msm.set(context, coordinates=puw.quantity(initial, "nm"))
    _set_restraint_centers(context, restraint, centers[0])
    context.setVelocitiesToTemperature(temperature, seed + 2)
    if equilibration_steps:
        integrator.step(equilibration_steps)

    structures = np.empty((n_structures, *initial.shape[1:]))
    velocities = np.empty_like(structures)
    energies = np.empty((n_structures, 3))
    structures[0], velocities[0], energies[0] = _observe(context, restraint)
    for index in range(1, n_structures):
        stage = stages[index]
        if stage == "pull":
            _set_restraint_centers(context, restraint, centers[index])
        elif stage == "release" and stages[index - 1] != stage:
            context.setParameter(restraint[0].getGlobalParameterName(0), 0.0)
        integrator.step(increments[index])
        structures[index], velocities[index], energies[index] = _observe(
            context, restraint
        )

    system = msm.remove(template, structure_indices=0, in_place=False)
    msm.append_structures(
        system,
        Structures(
            coordinates=puw.quantity(structures, "nm"),
            velocities=puw.quantity(velocities, "nm/ps"),
            time=puw.quantity(steps * time_step, "ps"),
        ),
        in_place=True,
    )
    if _chemical_states(system, n_structures) != [state] * n_structures:
        msm.set(system, structure_chemical_state_index=[state] * n_structures)
    node_coordinates = _coordinates_nm(system)[:, nodes]
    coefficients, realized = None, None
    if not adaptive:
        anchors = targets.reference_coordinates_nm[targets.node_indices_on_output]
        basis = targets.mode_directions.reshape(len(targets.mode_indices), -1)
        moved = (node_coordinates - anchors).reshape(n_structures, -1)
        fit, _, rank, _ = np.linalg.lstsq(basis.T, moved.T, rcond=None)
        if rank != len(basis):
            invalid("refined_path", "independent directions on the guided nodes")
        coefficients = puw.quantity(scheduled, "nm")
        realized = puw.quantity(fit.T, "nm")
    gap = (node_coordinates - centers).reshape(n_structures, -1)
    rms = np.linalg.norm(gap, axis=1) / np.sqrt(len(nodes))
    force_field, bias, kinetic = energies.T
    methods = [
        "normal_mode_guided_md",
        "collective_md",
        f"molsysmt:{msm.__version__}",
        f"openmm:{openmm.__version__}",
    ]
    if openmm.__version__.split(".", 1)[0] == "8":
        methods.append("openmm8")
    return GuidedModePath(
        system,
        targets,
        refined_path.atom_map,
        steps,
        np.asarray(stages),
        coefficients,
        realized,
        puw.quantity(rms, "nm"),
        puw.quantity(force_field, "kJ/mol"),
        puw.quantity(bias, "kJ/mol"),
        puw.quantity(kinetic, "kJ/mol"),
        parameters={
            "source_refinement": deepcopy(parameters),
            "source_refinement_attribution": deepcopy(refined_path.attribution),
            "source_structure_index": start_index,
            "chemical_state_index": state,
            "platform": context.getPlatform().getName(),
            "integrator": type(integrator).__name__,
            "time_step": {"value": time_step, "unit": "ps"},
            "temperature": {"value": temperature, "unit": "kelvin"},
            "friction": {"value": friction, "unit": "1/ps"},
            "restraint_strength": {"value": restraint_strength, "unit": "kJ/mol/nm**2"},
            "steps_per_interval": steps_per_interval,
            "steps_per_update": steps_per_update,
            "equilibration_steps": equilibration_steps,
            "hold_steps": hold_steps,
            "release_steps": release_steps,
            "reverse": reverse,
            "seed": seed,
            "integrator_seed": seed + 1,
            "velocity_seed": seed + 2,
        },
        attribution=record("drive_mode_path", methods),
    )
