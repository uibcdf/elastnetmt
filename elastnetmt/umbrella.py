"""Fixed-center umbrella sampling along a rigid-motion-invariant ANM path coordinate."""

from copy import deepcopy
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from scipy.constants import R
from smonitor import signal

from ._ackredit import record
from ._private.arguments import invalid, mechanical_quantity
from ._pyunitwizard import puw
from .dynamics import ConformationalPath
from .guided_dynamics import _model_for_path
from .refinement import RefinedModePath, _mapped_atoms
from .sampling import (
    ModeSamples,
    _chemical_states,
    _coordinates_nm,
    _path_target_coordinates,
    _read_mapped_path,
    _source_atom_indices,
    _target_atom_axes,
    _write_mapped_path,
)

_SCHEMA = "elastnetmt.umbrella_samples@1"
_CARTESIAN_SCHEMA = "elastnetmt.umbrella_cartesian_samples@1"
_AXES = ("atom_map", "window_structure_indices", "window_indices", "integration_steps")
_UNITS = {
    "centers": "nm",
    "reaction_coordinate": "nm",
    "bias_energies": "kJ/mol",
    "force_field_energy": "kJ/mol",
}
_SCHEMAS = {
    _SCHEMA: (_UNITS, ModeSamples),
    _CARTESIAN_SCHEMA: (_UNITS, ConformationalPath),
}


@dataclass(frozen=True)
class UmbrellaSamples:
    """Independently seeded fixed-center samples, ordered by window then time.

    ``bias_energies[k, n]`` is the harmonic bias from window k at structure
    n, including under windows other than the one that generated it.
    ``window_structure_indices`` maps window rows to the source refined path.
    ``integration_steps`` and MolSysMT times are relative to each window's
    equilibration interval. Outputs include all recorded production structures.
    """

    molecular_system: object
    targets: ModeSamples | ConformationalPath
    atom_map: np.ndarray
    window_structure_indices: np.ndarray
    window_indices: np.ndarray
    integration_steps: np.ndarray
    centers: object
    reaction_coordinate: object
    bias_energies: object
    force_field_energy: object
    parameters: dict
    attribution: dict

    def __post_init__(self):
        for name in _AXES:
            axis = getattr(self, name).copy()
            axis.flags.writeable = False
            object.__setattr__(self, name, axis)

    @property
    def structure_indices(self):
        return np.arange(len(self.window_indices))

    @property
    def node_indices_on_output(self):
        _, nodes = _target_atom_axes(self.targets)
        return self.atom_map[nodes]

    @property
    def sample_counts(self):
        """Raw production counts per window, before decorrelation."""
        return np.bincount(
            self.window_indices, minlength=len(self.window_structure_indices)
        )

    @property
    def source_atom_indices(self):
        """Original atom indices by prepared atom, with -1 for unmapped atoms."""
        return _source_atom_indices(self.molecular_system, self.targets, self.atom_map)

    @property
    def reduced_potentials(self):
        """Reduced potential matrix for a common-temperature MBAR handoff."""
        field = puw.get_value(self.force_field_energy, to_unit="kJ/mol")
        biases = puw.get_value(self.bias_energies, to_unit="kJ/mol")
        return (field[None, :] + biases) / (
            R * self.parameters["temperature"]["value"] / 1000
        )

    def save(self, path):
        """Archive structures, window membership, cross-window energies and provenance."""
        arrays = {name: getattr(self, name) for name in _AXES}
        arrays.update(
            {
                name: puw.get_value(getattr(self, name), to_unit=unit)
                for name, unit in _UNITS.items()
            }
        )
        _check_result(self.molecular_system, self.targets, arrays, self.parameters)
        schema = (
            _CARTESIAN_SCHEMA
            if isinstance(self.targets, ConformationalPath)
            else _SCHEMA
        )
        _write_mapped_path(path, self, schema, _UNITS, arrays)

    @classmethod
    def load(cls, path):
        """Reopen samples and the reweighting handoff without running OpenMM."""
        system, targets, arrays, data = _read_mapped_path(path, _AXES, _SCHEMAS)
        _check_result(system, targets, arrays, data["parameters"])
        return cls(
            system,
            targets,
            parameters=data["parameters"],
            attribution=data["attribution"],
            **{name: arrays[name] for name in _AXES},
            **{name: puw.quantity(arrays[name], unit) for name, unit in _UNITS.items()},
        )


def _window_axis(value, count):
    indices = np.arange(count) if value is None else np.asarray(value)
    if (
        indices.ndim != 1
        or indices.dtype.kind not in "iu"
        or len(indices) < 2
        or np.any(indices < 0)
        or np.any(indices >= count)
        or np.any(indices[1:] <= indices[:-1])
    ):
        invalid(
            "window_structure_indices",
            "at least two increasing distinct refined structure indices",
        )
    return indices.astype(int, copy=False)


def _production_axis(windows, production_steps, stride):
    steps = np.arange(stride, production_steps + 1, stride, dtype=np.int64)
    return np.repeat(np.arange(len(windows)), len(steps)), np.tile(steps, len(windows))


def _check_result(system, targets, arrays, parameters):
    windows = _window_axis(
        arrays["window_structure_indices"], len(targets.structure_indices)
    )
    xyz = _coordinates_nm(system)
    n_samples = len(arrays["window_indices"])
    if (
        xyz.ndim != 3
        or xyz.shape[0] != n_samples
        or xyz.shape[2] != 3
        or not np.isfinite(xyz).all()
    ):
        invalid("path", "finite structures on the umbrella sample axis")
    _mapped_atoms(targets, arrays["atom_map"], xyz.shape[1])
    production, stride = (
        parameters.get("production_steps"),
        parameters.get("sample_stride"),
    )
    if (
        type(production) is not int
        or type(stride) is not int
        or stride < 1
        or production < stride
        or production % stride
        or production // stride * len(windows) != n_samples
    ):
        invalid("path", "consistent window production lengths and sampling stride")
    expected = _production_axis(windows, production, stride)
    if any(
        arrays[name].dtype.kind not in "iu" or not np.array_equal(arrays[name], axis)
        for name, axis in zip(
            ("window_indices", "integration_steps"), expected, strict=True
        )
    ):
        invalid("path", "ordered contiguous samples within each window")
    for name, shape in (
        ("centers", (len(windows),)),
        ("reaction_coordinate", (n_samples,)),
        ("bias_energies", (len(windows), n_samples)),
        ("force_field_energy", (n_samples,)),
    ):
        values = arrays[name]
        if (
            values.shape != shape
            or values.dtype.kind not in "iuf"
            or not np.isfinite(values).all()
        ):
            invalid("path", "finite records on the saved window and sample axes")
    for name, unit in (
        ("temperature", "kelvin"),
        ("time_step", "ps"),
        ("restraint_strength", "kJ/mol/nm**2"),
    ):
        value = parameters.get(name)
        if (
            not isinstance(value, dict)
            or value.get("unit") != unit
            or type(value.get("value")) not in (int, float)
            or not np.isfinite(value["value"])
            or value["value"] <= 0
        ):
            invalid("path", f"a positive {name} recorded in {unit}")
    time = msm.get(system, time=True)
    if (
        time is None
        or np.shape(puw.get_value(time, to_unit="ps")) != (n_samples,)
        or not np.allclose(
            puw.get_value(time, to_unit="ps"),
            expected[1] * parameters["time_step"]["value"],
            rtol=1e-12,
            atol=0,
        )
        or _chemical_states(system, n_samples)
        != [parameters.get("chemical_state_index")] * n_samples
    ):
        invalid("path", "timed window structures with the recorded chemical state")
    cross_bias = _biases(
        arrays["reaction_coordinate"],
        arrays["centers"],
        parameters["restraint_strength"]["value"],
    )
    if np.any(np.diff(arrays["centers"]) <= 0) or not np.allclose(
        arrays["bias_energies"], cross_bias
    ):
        invalid("path", "strictly ordered centers and consistent cross-window biases")
    if isinstance(targets, ConformationalPath):
        centers, distance = _window_centers(_path_target_coordinates(targets), windows)
        endpoint = parameters.get("endpoint_rmsd")
        if (
            not isinstance(endpoint, dict)
            or endpoint.get("unit") != "nm"
            or type(endpoint.get("value")) not in (int, float)
            or not np.isclose(endpoint["value"], distance, rtol=1e-10, atol=1e-12)
            or not np.allclose(arrays["centers"], centers, rtol=1e-10, atol=1e-12)
        ):
            invalid(
                "path",
                "window centers calibrated against the archived endpoint geometries",
            )


def _calibrate(targets, tolerance):
    from molsysmt.native import Structures

    system = Structures(coordinates=puw.quantity(targets, "nm"))
    distances = [
        puw.get_value(
            msm.structure.get_least_rmsd(
                system, selection="all", reference_structure_index=index, parallel=False
            ),
            to_unit="nm",
        )
        for index in (0, len(targets) - 1)
    ]
    endpoint_distance = float(distances[0][-1])
    if endpoint_distance <= tolerance or not np.isfinite(endpoint_distance):
        invalid(
            "refined_path", "distinct endpoint geometries after rigid superposition"
        )
    return (distances[0] ** 2 - distances[1] ** 2) / (
        2 * endpoint_distance
    ), endpoint_distance


def _window_centers(targets, windows):
    progress, distance = _calibrate(targets, 1e-10)
    centers = progress[windows]
    if not np.isfinite(centers).all() or np.any(np.diff(centers) <= 1e-10):
        invalid(
            "window_structure_indices",
            "strictly increasing and distinct aligned umbrella centers",
        )
    return centers, distance


def _umbrella_force(first, last, nodes, distance, strength):
    import openmm
    from openmm import unit

    force = openmm.CustomCVForce(
        "0.5*enm_umbrella_k*((rminus^2-rplus^2)/enm_umbrella_denominator-enm_umbrella_center)^2"
    )
    for name, positions in (("rminus", first), ("rplus", last)):
        force.addCollectiveVariable(
            name, openmm.RMSDForce(positions * unit.nanometer, list(nodes))
        )
    force.addGlobalParameter("enm_umbrella_k", strength)
    force.addGlobalParameter("enm_umbrella_denominator", 2 * distance)
    force.addGlobalParameter("enm_umbrella_center", 0.0)
    return force


def _read_cv(force, context, distance):
    first, last = force.getCollectiveVariableValues(context)
    return (first**2 - last**2) / (2 * distance)


def _biases(coordinate, centers, strength):
    return 0.5 * strength * (coordinate[None, :] - centers[:, None]) ** 2


@signal(tags=["enm", "sampling", "umbrella"])
@arg_digest()
@dep_digest("openmm")
def sample_umbrella(
    refined_path,
    *,
    equilibration_steps,
    production_steps,
    sample_stride,
    window_structure_indices=None,
    restraint_strength=None,
    temperature="300 kelvin",
    friction="1/ps",
    time_step="1 femtosecond",
    seed=0,
    max_structures=256,
    openmm_system=None,
    platform="CPU",
    skip_digestion=False,
):
    """Sample fixed harmonic windows along a pair of aligned endpoint RMSDs.

    The distance coordinate is the difference of squared least-RMSDs to
    the two prescribed endpoint node geometries, divided by twice the
    least-RMSD between endpoints. Each RMSD optimally superposes the same
    mapped nodes. The coordinate is invariant to global translations and
    rotations and has length units. It measures progress between these
    references using an aligned distance contrast.

    Each window starts from its converged refined structure and uses
    independent velocity and integrator seeds. Its center is evaluated on
    the corresponding prescribed geometry and held fixed through both
    equilibration and production. Give production steps as a multiple of
    the sampling stride. The result supplies the data for overlap and
    decorrelation checks and reweighting.

    For an adaptive path, use the saved geometries in node order. Select
    structures whose endpoint-distance contrast is strictly increasing on
    the chosen window axis.
    """
    import openmm
    from molsysmt.native import Structures

    if not isinstance(refined_path, RefinedModePath):
        invalid("refined_path", "a RefinedModePath result")
    targets = refined_path.targets
    target_count = len(targets.structure_indices)
    windows = _window_axis(window_structure_indices, target_count)
    if not np.all(refined_path.converged[windows]):
        invalid("refined_path", "converged refined structures for all chosen windows")
    if production_steps % sample_stride:
        invalid("production_steps", "an integer multiple of sample_stride")
    samples_per_window = production_steps // sample_stride
    count = len(windows) * samples_per_window
    if count > max_structures:
        invalid(
            "max_structures", f"at least {count} for the umbrella production schedule"
        )
    if seed + 2 * len(windows) > 2**31 - 1:
        invalid(
            "seed", "a value allowing distinct positive OpenMM seeds for all windows"
        )
    if max(equilibration_steps, sample_stride) > 2**31 - 1:
        invalid(
            "sample_stride",
            "equilibration and integration blocks fitting an OpenMM step count",
        )
    bath = mechanical_quantity(temperature, "temperature", "kelvin")
    source = refined_path.parameters
    strength = (
        source["restraint_strength"]["value"]
        if restraint_strength is None
        else restraint_strength
    )
    if strength <= 0:
        invalid("restraint_strength", "a strictly positive umbrella spring constant")
    nodes = refined_path.node_indices_on_output
    prescribed = _path_target_coordinates(targets)
    centers, distance = _window_centers(prescribed, windows)

    template = msm.extract(refined_path.molecular_system, structure_indices=windows[0])
    starting = puw.get_value(
        msm.get(
            refined_path.molecular_system, coordinates=True, structure_indices=windows
        ),
        to_unit="nm",
    )
    state = _chemical_states(template, 1)[0]
    if (
        _chemical_states(refined_path.molecular_system, target_count)
        != [source["chemical_state_index"]] * target_count
        or msm.get(template, reference_chemical_state_index=True)
        != source["mechanics_chemical_state_index"]
    ):
        invalid("refined_path", "the chemical state used in the source refinement")
    model = _model_for_path(template, refined_path, openmm_system)
    first, last = starting[0].copy(), starting[0].copy()
    first[nodes], last[nodes] = prescribed[0], prescribed[-1]
    restraint = _umbrella_force(first, last, nodes, distance, strength)
    forces = model.getForces()
    existing_parameters = {
        force.getGlobalParameterName(index)
        for force in forces
        if hasattr(force, "getNumGlobalParameters")
        for index in range(force.getNumGlobalParameters())
    }
    names = {
        restraint.getGlobalParameterName(i)
        for i in range(restraint.getNumGlobalParameters())
    }
    if names & existing_parameters:
        invalid("openmm_system", "unused global parameter names for the umbrella bias")
    used = {force.getForceGroup() for force in forces}
    group = next((index for index in range(31, -1, -1) if index not in used), None)
    if group is None:
        invalid("openmm_system", "an unused force group for the umbrella bias")
    restraint.setForceGroup(group)
    force_index = model.addForce(restraint)
    restraint = model.getForce(force_index)
    context = msm.convert(
        model,
        to_form="openmm.Context",
        platform=platform,
        temperature=puw.quantity(bath, "kelvin"),
        friction=puw.quantity(friction, "1/ps"),
        time_step=puw.quantity(time_step, "ps"),
    )
    integrator = context.getIntegrator()
    coordinates = np.empty((count, *starting.shape[1:]))
    coordinate = np.empty(count)
    force_field = np.empty(count)
    for row, center in enumerate(centers):
        integrator.setRandomNumberSeed(seed + 2 * row + 1)
        context.reinitialize(preserveState=False)
        context.setParameter("enm_umbrella_center", float(center))
        msm.set(context, coordinates=puw.quantity(starting[row : row + 1], "nm"))
        context.setVelocitiesToTemperature(bath, seed + 2 * row + 2)
        if equilibration_steps:
            integrator.step(equilibration_steps)
        start = row * samples_per_window
        for index in range(start, start + samples_per_window):
            integrator.step(sample_stride)
            snapshot = context.getState(getPositions=True, getEnergy=True)
            coordinates[index] = puw.get_value(
                snapshot.getPositions(asNumpy=True), to_unit="nm"
            )
            coordinate[index] = _read_cv(restraint, context, distance)
            energy = puw.get_value(snapshot.getPotentialEnergy(), to_unit="kJ/mol")
            force_field[index] = (
                energy - 0.5 * strength * (coordinate[index] - center) ** 2
            )
    if not all(
        np.isfinite(values).all() for values in (coordinates, coordinate, force_field)
    ):
        invalid("refined_path", "finite integrated structures and umbrella energies")

    window_indices, integration_steps = _production_axis(
        windows, production_steps, sample_stride
    )
    system = msm.remove(template, structure_indices=0, in_place=False)
    msm.append_structures(
        system,
        Structures(
            coordinates=puw.quantity(coordinates, "nm"),
            time=puw.quantity(integration_steps * time_step, "ps"),
        ),
        in_place=True,
    )
    if _chemical_states(system, count) != [state] * count:
        msm.set(system, structure_chemical_state_index=[state] * count)
    methods = [
        "umbrella_sampling",
        f"molsysmt:{msm.__version__}",
        f"openmm:{openmm.__version__}",
    ]
    if openmm.__version__.split(".", 1)[0] == "8":
        methods.append("openmm8")
    return UmbrellaSamples(
        system,
        targets,
        refined_path.atom_map,
        windows,
        window_indices,
        integration_steps,
        puw.quantity(centers, "nm"),
        puw.quantity(coordinate, "nm"),
        puw.quantity(_biases(coordinate, centers, strength), "kJ/mol"),
        puw.quantity(force_field, "kJ/mol"),
        parameters={
            "source_refinement": deepcopy(source),
            "source_refinement_attribution": deepcopy(refined_path.attribution),
            "chemical_state_index": state,
            "reaction_coordinate": "difference_of_squared_endpoint_least_rmsds",
            "endpoint_rmsd": {"value": distance, "unit": "nm"},
            "temperature": {"value": bath, "unit": "kelvin"},
            "friction": {"value": friction, "unit": "1/ps"},
            "time_step": {"value": time_step, "unit": "ps"},
            "restraint_strength": {"value": strength, "unit": "kJ/mol/nm**2"},
            "platform": context.getPlatform().getName(),
            "integrator": type(integrator).__name__,
            "seed": seed,
            "equilibration_steps": equilibration_steps,
            "production_steps": production_steps,
            "sample_stride": sample_stride,
        },
        attribution=record("sample_umbrella", methods),
    )
