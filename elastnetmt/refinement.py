"""Physical refinement of mapped elastic-network samples."""

from dataclasses import dataclass
from inspect import signature

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import compose_atom_maps
from ._private.arguments import invalid
from ._private.interpolation import interpolation_references, prepare_projection
from ._private.mechanics import (
    force_group_energy,
    force_group_route,
    minimization_report_record,
)
from ._private.mechanics import mechanical_fingerprint as _mechanical_fingerprint
from ._private.rigid_sampling import output_blocks
from ._pyunitwizard import puw
from .dynamics import ConformationalPath, _trajectory
from .force_sampling import ForceResponseSamples
from .sampling import (
    _PROPOSAL_DESIGNS,
    ModeSamples,
    _chemical_states,
    _coordinates_nm,
    _path_target_coordinates,
    _read_mapped_path,
    _source_atom_indices,
    _target_atom_axes,
    _write_mapped_path,
)
from .torsion import TorsionalSamples

_SCHEMA = "elastnetmt.refined_mode_path@1"
_CARTESIAN_SCHEMA = "elastnetmt.refined_cartesian_path@1"
_INDEPENDENT_SCHEMA = "elastnetmt.refined_mode_samples@1"
_FORCE_SCHEMA = "elastnetmt.refined_force_response_samples@1"
_TORSION_SCHEMA = "elastnetmt.refined_torsional_samples@1"
_AXES = ("atom_map", "parent_structure_indices", "converged")
_HISTORY_UNITS = {
    "potential_energy": "kJ/mol",
    "penalty_energy": "kJ/mol",
    "penalty_strength": "kJ/(mol*nm**2)",
    "objective_gradient_rms": "kJ/(mol*nm)",
}
_CARTESIAN_UNITS = {
    "target_rms_error": "nm",
    "force_field_energy": "kJ/mol",
    "restraint_energy": "kJ/mol",
    "force_rms": "kJ/mol/nm",
}
_UNITS = {**_CARTESIAN_UNITS, "realized_coefficients": "nm", "off_subspace_rms": "nm"}
_SCHEMAS = {
    _SCHEMA: (_UNITS, ModeSamples),
    _CARTESIAN_SCHEMA: (_CARTESIAN_UNITS, ConformationalPath),
    _INDEPENDENT_SCHEMA: (_UNITS, ModeSamples),
    _FORCE_SCHEMA: (_CARTESIAN_UNITS, ForceResponseSamples),
    _TORSION_SCHEMA: (_CARTESIAN_UNITS, TorsionalSamples),
}


@dataclass(frozen=True)
class RefinedModePath:
    """Minimized structures, their geometric targets and per-structure results.

    ``atom_map`` maps the sampled atom axis to the prepared atom axis and uses
    -1 for absent atoms. ``parent_structure_indices`` records the initialization
    order. It uses -1 at the common starting structure and at every structure
    in an independent run. Every finite result is retained. ``force_rms``
    is the RMS of the physical force components on the mobile atoms. For
    constrained minimization, ``converged`` uses the MolSysMT report with
    the constraint penalties and distance errors, which is stored per
    structure in ``parameters["minimization_reports"]``. A missing engine
    convergence measurement leaves ``converged`` false. Length diagnostics
    use the reference Cartesian axes.
    ``realized_coefficients`` and ``off_subspace_rms`` are available for
    fixed-basis mode samples and traversals. Cartesian targets have ``None``
    for these fields.
    """

    molecular_system: object
    targets: ModeSamples | ConformationalPath | ForceResponseSamples | TorsionalSamples
    atom_map: np.ndarray
    parent_structure_indices: np.ndarray
    converged: np.ndarray
    target_rms_error: object
    realized_coefficients: object | None
    off_subspace_rms: object | None
    force_field_energy: object
    restraint_energy: object
    force_rms: object
    parameters: dict
    attribution: dict

    def __post_init__(self):
        for name in _AXES:
            value = getattr(self, name).copy()
            value.flags.writeable = False
            object.__setattr__(self, name, value)

    @property
    def structure_indices(self):
        """Zero-based indices in the common target and refined structure order."""
        return self.targets.structure_indices

    @property
    def node_indices_on_output(self):
        """Prepared atom indices of the restrained nodes in target order."""
        _, nodes = _target_atom_axes(self.targets)
        return self.atom_map[nodes]

    @property
    def source_atom_indices(self):
        """Original atom indices by prepared atom, with -1 for unmapped atoms."""
        return _source_atom_indices(self.molecular_system, self.targets, self.atom_map)

    @property
    def is_ordered_path(self):
        """Whether the refined targets define an ordered traversal for dynamics."""
        return isinstance(self.targets, ConformationalPath) or (
            isinstance(self.targets, ModeSamples)
            and self.targets.parameters.get("design") == "traverse"
        )

    def save(self, path):
        """Write a portable result with its geometric targets and refined structures."""
        schema = _refinement_schema(self.targets)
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
        """Restore portable targets, refined MolSysMT structures and diagnostics."""
        molecular_system, targets, arrays, metadata = _read_mapped_path(
            path, _AXES, _SCHEMAS
        )
        if metadata["schema"] != _refinement_schema(targets):
            invalid("path", "a refinement archive schema matching the target design")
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


def _refinement_schema(targets):
    if isinstance(targets, TorsionalSamples):
        return _TORSION_SCHEMA
    if isinstance(targets, ForceResponseSamples):
        return _FORCE_SCHEMA
    if isinstance(targets, ConformationalPath):
        return _CARTESIAN_SCHEMA
    if (
        isinstance(targets, ModeSamples)
        and targets.parameters.get("design") in _PROPOSAL_DESIGNS
    ):
        return _INDEPENDENT_SCHEMA
    return _SCHEMA


def _ordered_refinement_targets(refined_path):
    if not isinstance(refined_path, RefinedModePath):
        invalid("refined_path", "a RefinedModePath result")
    if not refined_path.is_ordered_path:
        invalid(
            "refined_path", "an ordered refinement from traverse_modes or adaptive_anm"
        )
    return refined_path.targets


def _restraint_targets(samples):
    if isinstance(samples, TorsionalSamples):
        return _coordinates_nm(samples.molecular_system)[:, samples.atom_indices]
    if isinstance(samples, ForceResponseSamples):
        return samples._target_coordinates_nm()
    return _path_target_coordinates(samples)


def _initialization_targets(samples, mapping, nodes, centers):
    if (
        not isinstance(samples, ForceResponseSamples)
        or samples.environment_direction is None
    ):
        return nodes, centers
    output = samples.environment_indices_on_output
    mapped = mapping[output] >= 0
    environment = (
        samples.reference_coordinates_nm[output[mapped]]
        + (samples._environment_displacements_nm()[:, mapped])
    )
    return (
        np.concatenate((nodes, mapping[output[mapped]])),
        np.concatenate((centers, environment), axis=1),
    )


def _rigid_initialization(samples, template, nodes, initial):
    anchors = samples.reference_coordinates_nm[samples.node_indices_on_output]
    if not np.allclose(initial[nodes], anchors, rtol=1e-12, atol=1e-12):
        invalid("prepared_system", "mapped RTB nodes matching the reference geometry")
    blocks = samples._rigid_blocks()
    prepared_blocks = output_blocks(template, nodes, np.arange(len(initial)), blocks)
    return samples._rigid_response_coordinates(initial, blocks, prepared_blocks)


def _check_result(molecular_system, samples, arrays, parameters):
    independent = parameters.get("independent", False)
    if type(independent) is not bool:
        invalid("path", "a boolean independent refinement flag")
    root = _reference_index(samples, independent=independent)
    count = len(samples.structure_indices)
    xyz = _coordinates_nm(molecular_system)
    if (
        xyz.ndim != 3
        or xyz.shape[0] != count
        or xyz.shape[2] != 3
        or not np.isfinite(xyz).all()
    ):
        invalid("path", "finite refined coordinates on the saved structure axis")
    mapping = _mapped_atoms(samples, arrays["atom_map"], xyz.shape[1])
    if parameters.get("initialization") == "proposal":
        _proposal_atom_order(mapping, xyz.shape[1])
    elif isinstance(samples, TorsionalSamples):
        invalid("path", "initialization from the finite torsional proposals")
    if isinstance(samples, ForceResponseSamples):
        rigid = samples.parameters.get("reconstruction") == "rigid_blocks"
        if (parameters.get("initialization") == "rigid_blocks") != rigid:
            invalid(
                "path", "a recorded initialization matching the force reconstruction"
            )
        environment = mapping[samples.environment_indices_on_output]
        if parameters.get("initialization_environment_atom_indices", []) != (
            environment[environment >= 0].tolist()
        ):
            invalid("path", "the prepared atom axis of the initialized environment")
    parents = np.full(count, -1, dtype=int)
    if not independent:
        parents[:root] = np.arange(1, root + 1)
        parents[root + 1 :] = np.arange(root, count - 1)
    if (
        not np.array_equal(arrays["parent_structure_indices"], parents)
        or arrays["parent_structure_indices"].dtype.kind not in "iu"
        or arrays["converged"].shape != (count,)
        or arrays["converged"].dtype.kind != "b"
        or parameters.get("reference_structure_index", -1) != root
        or _chemical_states(molecular_system, count)
        != [parameters.get("chemical_state_index")] * count
    ):
        invalid(
            "path", "the reference, branch order and chemical state of the refinement"
        )
    constraint_count = parameters.get("constraint_count", 0)
    reports = parameters.get("minimization_reports")
    stride = parameters.get("history_stride")
    if (
        type(constraint_count) is not int
        or constraint_count < 0
        or (stride is not None and (type(stride) is not int or stride < 1))
        or bool(constraint_count or stride) != (reports is not None)
    ):
        invalid(
            "path",
            "minimization reports consistent with constraints and history settings",
        )
    if reports is not None:
        if (
            not isinstance(reports, list)
            or len(reports) != count
            or any(
                not isinstance(report, dict)
                or report.get("schema") != "molsysmt.energy_minimization@1"
                or "converged" not in report
                or (
                    report["converged"] is not None
                    and type(report["converged"]) is not bool
                )
                for report in reports
            )
            or (
                constraint_count
                and not np.array_equal(
                    arrays["converged"],
                    [report["converged"] is True for report in reports],
                )
            )
        ):
            invalid(
                "path",
                "ordered minimization reports matching the constrained convergence flags",
            )
    _check_minimization_restarts(parameters, reports, count)
    if reports is not None:
        for report in reports:
            _check_optimizer_history(report, stride, constraint_count)
        for previous in parameters.get("preceding_minimization_reports") or ():
            for report in previous:
                _check_optimizer_history(report, stride, constraint_count)
    modal = isinstance(samples, ModeSamples)
    for name in _UNITS if modal else _CARTESIAN_UNITS:
        values = arrays[name]
        shape = (
            samples.coefficients_nm.shape
            if name == "realized_coefficients"
            else (count,)
        )
        if (
            values.shape != shape
            or values.dtype.kind not in "iuf"
            or not np.isfinite(values).all()
        ):
            invalid("path", "finite diagnostics on the saved structure and mode axes")
    if not modal or root is None:
        centers = _restraint_targets(samples)
        _, node_positions = _target_atom_axes(samples)
        nodes = mapping[node_positions]
        measured = np.linalg.norm(xyz[:, nodes] - centers, axis=(1, 2)) / np.sqrt(
            len(nodes)
        )
        if not np.allclose(
            measured, arrays["target_rms_error"], rtol=1e-10, atol=1e-12
        ):
            invalid(
                "path",
                "target RMS errors consistent with the saved restraint centers",
            )


def _reference_index(samples, *, independent):
    if isinstance(samples, TorsionalSamples):
        if not independent:
            invalid("independent", "True for torsional proposals")
        return None
    if isinstance(samples, ForceResponseSamples):
        if not independent:
            invalid("independent", "True for proposals from sample_force_response")
        return None
    if isinstance(samples, ConformationalPath):
        if samples.join_structure_index is not None and not samples.converged:
            invalid(
                "samples",
                "a bidirectional path whose branches have met before refinement",
            )
        return 0
    if not isinstance(samples, ModeSamples):
        invalid(
            "samples",
            "an elastic-network traversal, adaptive path or set of geometric proposals",
        )
    design = samples.parameters.get("design")
    if design in _PROPOSAL_DESIGNS:
        if not independent:
            invalid(
                "independent",
                "True for proposals from sample_modes or fit_mode_samples",
            )
        return None
    if design != "traverse":
        invalid(
            "samples",
            "a result from traverse_modes, adaptive_anm, sample_modes or fit_mode_samples",
        )
    direction = samples.parameters.get("direction")
    steps = samples.parameters.get("steps_per_direction")
    if (
        direction not in ("positive", "negative", "both")
        or type(steps) is not int
        or steps <= 0
        or len(samples.coefficients_nm) != (2 if direction == "both" else 1) * steps + 1
    ):
        invalid("samples", "a consistent ordered traversal")
    reference_index = 0 if direction == "positive" else steps
    if np.any(samples.coefficients_nm[reference_index]):
        invalid("samples", "zero coefficients at the traversal reference")
    return reference_index


def _prepared_template(samples, source, atom_map, reference_index):
    atoms, _ = _target_atom_axes(samples)
    if source is None:
        if atom_map is not None:
            invalid("atom_map", "a prepared_system to map onto")
        if (
            isinstance(samples, ConformationalPath)
            and len(atoms) < samples.parameters["source_atom_count"]
        ):
            invalid(
                "prepared_system",
                "a complete prepared system and atom map for a path on a node subset",
            )
        source = msm.extract(
            samples.molecular_system,
            structure_indices=0 if reference_index is None else reference_index,
        )
        if reference_index is None and not isinstance(samples, TorsionalSamples):
            msm.set(
                source,
                coordinates=puw.quantity(samples.reference_coordinates_nm[None], "nm"),
            )
        return source, np.arange(len(atoms))

    template = msm.convert(source, to_form="molsysmt.MolSys")
    if msm.get(template, n_structures=True) != 1:
        invalid(
            "prepared_system",
            "exactly one prepared structure in the target Cartesian coordinates",
        )
    if isinstance(atom_map, dict):
        composed = compose_atom_maps([atom_map])
        if composed["n_output_atoms"] != msm.get(template, n_atoms=True):
            invalid("atom_map", "the actual prepared atom axis")
        atom_map = composed["source_to_output_atom_indices"]
    if atom_map is None:
        invalid("atom_map", "an explicit source-to-prepared atom correspondence")
    return template, _mapped_atoms(samples, atom_map, msm.get(template, n_atoms=True))


def _mapped_atoms(samples, atom_map, count):
    indices = np.asarray(atom_map)
    atoms, node_positions = _target_atom_axes(samples)
    if (
        indices.shape != atoms.shape
        or indices.dtype.kind not in "iu"
        or np.any(indices < -1)
        or np.any(indices >= count)
    ):
        invalid("atom_map", "one prepared atom index or -1 for each sampled atom")
    covered = indices[indices >= 0]
    nodes = indices[node_positions]
    if np.any(nodes < 0) or len(np.unique(covered)) != len(covered):
        invalid("atom_map", "a one-to-one mapping that covers every modeled node")
    return indices.astype(int, copy=False)


def _proposal_atom_order(mapping, n_atoms):
    order = np.argsort(mapping)
    if not np.array_equal(mapping[order], np.arange(n_atoms)):
        invalid(
            "atom_map", "a complete atom correspondence for proposal initialization"
        )
    return order


def _attach_restraint(context, template, nodes, strength, *, preserve_state=True):
    from molsysmt.third_party.openmm.forces import pin_atoms

    system = context.getSystem()
    occupied = {term.getForceGroup() for term in system.getForces()}
    group = next((group for group in range(31, -1, -1) if group not in occupied), None)
    if group is None:
        invalid("prepared_system", "an unused OpenMM force group for the restraints")
    force = pin_atoms(
        template,
        selection=nodes,
        force_constant=puw.quantity(strength, "kJ/mol/nm**2"),
        pbc=False,
        return_force=True,
        force_group=group,
    )
    if force.getGlobalParameterName(0) in context.getParameters():
        invalid(
            "openmm_system",
            "an unused OpenMM parameter name for the restraint strength",
        )
    index = system.addForce(force)
    context.reinitialize(preserveState=preserve_state)
    # Bind through the actual OpenMM particle indices regardless of selection ordering.
    term = system.getForce(index)
    particles = [
        term.getParticleParameters(i)[0] for i in range(term.getNumParticles())
    ]
    if len(particles) != len(nodes) or set(particles) != set(nodes):
        invalid("atom_map", "an exact restraint-to-particle correspondence")
    return term, index, nodes


def _set_restraint_centers(context, restraint, centers):
    from molsysmt.third_party.openmm.forces import set_pinned_atom_centers

    _, index, nodes = restraint
    set_pinned_atom_centers(context, index, nodes, puw.quantity(centers, "nm"))


def _check_optimizer_history(report, stride, constraint_count):
    """Check the sampled callback axis for one attempt, including zero iterations."""
    if stride is None and "optimizer_history" not in report:
        return
    history = report.get("optimizer_history")
    iterations = report.get("iterations")
    if (
        stride is None
        or not isinstance(history, dict)
        or history.get("schema") != "molsysmt.openmm_optimizer_history@1"
        or history.get("units") != _HISTORY_UNITS
        or type(history.get("stride")) is not int
        or history.get("stride") != stride
        or type(iterations) is not int
        or type(report.get("max_iterations")) is not int
        or not 0 <= iterations <= report["max_iterations"]
        or not isinstance(history.get("rows"), list)
        or type(history.get("max_records")) is not int
        or history["max_records"] < 1
        or len(history["rows"]) > history["max_records"]
        or type(history.get("omitted_callbacks")) is not int
        or history.get("omitted_callbacks") != iterations - len(history["rows"])
        or type(history.get("truncated_by_limit")) is not bool
        or (
            history["truncated_by_limit"]
            and (
                len(history["rows"]) != history["max_records"]
                or not history["omitted_callbacks"]
            )
        )
    ):
        invalid("path", "a bounded optimizer history matching the minimization attempt")
    previous = 0
    phase = -1
    for row in history["rows"]:
        callback = row.get("callback") if isinstance(row, dict) else None
        if type(callback) is not int or not previous < callback <= iterations:
            invalid("path", "increasing optimizer history callback indices")
        if (
            type(row.get("phase_start")) is not bool
            or type(row.get("local_iteration")) is not int
            or row["local_iteration"] < 0
            or type(row.get("penalty_phase")) is not int
            or row["penalty_phase"] < 0
            or row["penalty_phase"] < phase
            or (previous and row["phase_start"] != (row["penalty_phase"] > phase))
            or (
                not previous
                and not history["truncated_by_limit"]
                and (
                    callback != 1 or not row["phase_start"] or row["penalty_phase"] != 0
                )
            )
        ):
            invalid("path", "ordered penalty phases in the optimizer history")
        for key in (*_HISTORY_UNITS, "max_relative_constraint_error"):
            value = row.get(key)
            if (
                type(value) not in (float, int)
                or not -float("inf") < value < float("inf")
                or (key != "potential_energy" and value < 0)
            ):
                invalid(
                    "path",
                    "finite optimizer history measurements in the recorded units",
                )
        previous = callback
        phase = row["penalty_phase"]
    if previous != iterations:
        invalid("path", "a final optimizer history row at the last callback")
    if iterations and constraint_count:
        # The raw constrained objective and error precede the final projection.
        last = history["rows"][-1]
        force = report.get("force_rms")
        if (
            not isinstance(force, dict)
            or force.get("unit") != "kJ/mol/nm"
            or type(force.get("value")) not in (float, int)
            or not np.isclose(
                force["value"], last["objective_gradient_rms"], rtol=1e-12, atol=0
            )
            or report.get("last_reported_constraint_error")
            != last["max_relative_constraint_error"]
        ):
            invalid(
                "path", "optimizer history matching the last constrained observation"
            )


def _restartable_minimization(report):
    return (
        report.get("converged") is False
        and report.get("stop_reason") == "engine_returned"
        and report["iterations"] > 0
    )


def _check_minimization_restarts(parameters, final_reports, count):
    limit = parameters.get("max_restarts", 0)
    histories = parameters.get("preceding_minimization_reports")
    if type(limit) is not int or limit < 0 or bool(limit) != (histories is not None):
        invalid("path", "restart reports consistent with the minimization policy")
    if histories is None:
        return
    budget = parameters.get("max_iterations")
    if (
        final_reports is None
        or not parameters.get("constraint_count")
        or not isinstance(histories, list)
        or len(histories) != count
        or type(budget) is not int
        or budget < 1
    ):
        invalid("path", "a constrained restart schedule with one history per structure")
    for history, final in zip(histories, final_reports, strict=True):
        if not isinstance(history, list) or len(history) > limit:
            invalid("path", "a restart history within the declared count")
        remaining = budget
        for index, report in enumerate([*history, final]):
            iterations = report.get("iterations") if isinstance(report, dict) else None
            if (
                type(iterations) is not int
                or remaining < 1
                or not 0 <= iterations <= remaining
                or report.get("schema") != "molsysmt.energy_minimization@1"
                or report.get("max_iterations") != remaining
            ):
                invalid(
                    "path", "minimization attempts within one shared iteration budget"
                )
            if index < len(history) and not _restartable_minimization(report):
                invalid("path", "restarts following an inconclusive optimizer return")
            remaining -= iterations


def _minimize(
    context,
    restraint,
    positions,
    centers,
    tolerance,
    max_iterations,
    mobile,
    reports=None,
    max_restarts=0,
    history_stride=None,
):
    msm.set(context, coordinates=puw.quantity(positions[None], "nm"))
    if restraint is not None:
        _set_restraint_centers(context, restraint, centers)
    mechanics = msm.molecular_mechanics
    report_options = {"return_report": True} if reports is not None else {}
    if history_stride is not None:
        report_options["history_stride"] = history_stride
    threshold = puw.quantity(tolerance, "kJ/mol/nm")
    remaining = max_iterations
    for _ in range(max_restarts + 1):
        result = mechanics.potential_energy_minimization(
            context,
            in_place=True,
            force_tolerance=threshold,
            max_iterations=remaining,
            **report_options,
        )
        if reports is None:
            break
        report = minimization_report_record(result["report"])
        reports.append(report)
        remaining -= report["iterations"]
        if remaining <= 0 or not _restartable_minimization(report):
            break
    xyz = _coordinates_nm(context)[0]
    forces = puw.get_value(
        mechanics.get_forces(context, selection=mobile), to_unit="kJ/mol/nm"
    )
    total = puw.get_value(mechanics.get_potential_energy(context), to_unit="kJ/mol")
    restraint_energy = 0.0
    if restraint is not None:
        restraint_energy = force_group_energy(context, restraint[0].getForceGroup())
    force_rms = np.linalg.norm(forces) / np.sqrt(forces.size)
    diagnostics = (total - restraint_energy, restraint_energy, force_rms)
    if not np.isfinite(xyz).all() or not np.isfinite(diagnostics).all():
        invalid("prepared_system", "finite minimized coordinates, energies and forces")
    return xyz, diagnostics


@signal(tags=["enm", "sampling", "refinement"])
@arg_digest()
@dep_digest("openmm")
def refine_mode_path(
    samples,
    prepared_system=None,
    *,
    atom_map=None,
    restraint_strength,
    initialization="previous",
    independent=False,
    interpolation_scope="component",
    interpolation_engine="vectorized",
    forcefield=None,
    implicit_solvent=None,
    constraints=None,
    openmm_system=None,
    refinement_platform="CPU",
    force_tolerance="10 kJ/mol/nm",
    max_iterations=2000,
    max_restarts=0,
    history_stride=None,
    skip_digestion=False,
):
    """Minimize an isolated mode path or a set of independent proposals.

    Give the spring constant as an energy per squared length. Zero gives a
    free-minimization control with the same schedule and initialization.
    ``initialization`` chooses LinDelInt, translation by residue, or direct
    continuation from the previous minimized structure. For an ordered
    refinement both branches start at the same minimized reference. The
    force field, topology and context are reused. Prepare the chemistry
    before this operation.

    With ``independent=True``, initialize each target from the same prepared
    coordinates using LinDelInt or residue translation. Each structure is
    then minimized independently. Use residue translation and zero restraint
    strength for ANMD-style minimization. Proposals from ``sample_modes``
    or ``fit_mode_samples`` require independent refinement. They retain the
    coefficient row order and use the recorded reference coordinates when
    no prepared system is supplied. The result has one structure per
    coefficient row. ``sample_force_response`` proposals also require
    independent refinement and retain their signed amplitude order. Their
    original response remains available through ``targets``. The Cartesian
    response coordinates define the restraint centers. A recovered VSA
    environment provides additional initialization anchors for its mapped atoms.
    RTB force responses use ``initialization="rigid_blocks"`` to move the
    prepared blocks before minimization. Their mapped nodes must match the
    original reference geometry.

    Use ``initialization="proposal"`` with ``independent=True`` to minimize
    each complete structure from a torsional or Cartesian sampling result.
    The stored structure supplies the starting coordinates. For torsional
    samples its modeled atoms also supply the restraint centers. If a prepared
    system is given, the atom map must cover both systems completely.

    By default the sampled system supplies the prepared atom axis. To pass
    an explicitly prepared system, give a one-structure MolSysMT input in the
    same Cartesian axes and a source-to-prepared atom map on the sample's
    output atom axis. A MolSysMT atom map or its index vector is accepted.
    Each modeled atom must be represented once. Prepared atoms without a
    source participate in the mechanics and can receive interpolated movement.
    For an adaptive path on a node subset, supply the complete prepared
    system and a map from the path's node order to its prepared atoms. Use the
    archived adaptive structures as the restraint centers, beginning at
    structure 0. The result reports Cartesian target errors for all inputs
    and modal coefficients for fixed-basis samples and traversals.
    Bidirectional adaptive paths require a converged join before refinement.

    MolSysMT builds isolated mechanics with AMBER14 and unconstrained bonds
    by default. Pass ``constraints="hbonds"`` to constrain bonds to hydrogen.
    To use a model parameterized separately, supply ``prepared_system`` and
    an ``openmm_system`` with one particle per prepared atom in the same
    order and with nonperiodic interactions. Its own settings, including
    distance constraints, are authoritative. The supplied model is copied
    and its XML fingerprint is recorded.

    For constrained refinement, ``max_restarts`` limits the number of
    continuations after an inconclusive engine return that used at least
    one iteration. MolSysMT starts each continuation from the current
    structure with the same tolerance and restraint centers. Every call for
    a structure shares its ``max_iterations`` budget. The default is one
    minimization per structure. When enabled, preceding attempts are saved
    in ``parameters["preceding_minimization_reports"]`` on the structure axis.

    With a compatible MolSysMT, set ``history_stride`` to a positive integer
    to save bounded optimizer diagnostics for each attempt, including free
    minimizations. Each entry in ``parameters["minimization_reports"]`` then
    includes ``optimizer_history``. Sampling preserves the convergence criterion.

    Minimization uses the RMS of the Cartesian force components on mobile
    particles and a per-structure iteration cap. A finite result above the
    tolerance is retained as a flagged structure and remains the next
    starting point for its branch. Retain the restraints at each stored
    structure. The molecular result holds steady-state structural proposals.
    """
    import openmm

    if (
        history_stride is not None
        and "history_stride"
        not in signature(
            msm.molecular_mechanics.potential_energy_minimization
        ).parameters
    ):
        invalid("history_stride", "a MolSysMT version supporting optimizer history")
    if restraint_strength is None:
        invalid("restraint_strength", "an explicit nonnegative force constant")
    rigid = (
        isinstance(samples, ForceResponseSamples)
        and samples.parameters.get("reconstruction") == "rigid_blocks"
    )
    if rigid and initialization != "rigid_blocks":
        invalid("initialization", "rigid_blocks for an RTB force-response refinement")
    if initialization == "rigid_blocks" and not rigid:
        invalid("samples", "RTB force-response targets for rigid_blocks initialization")
    if independent and initialization == "previous":
        invalid(
            "initialization",
            "lindelint, residue or proposal for independent refinement",
        )
    if initialization == "proposal" and not independent:
        invalid("initialization", "independent refinement for each stored proposal")
    if isinstance(samples, TorsionalSamples) and initialization != "proposal":
        invalid("initialization", "proposal for finite torsional samples")
    reference_index = _reference_index(samples, independent=independent)
    modal = isinstance(samples, ModeSamples)
    centers = _restraint_targets(samples)
    template, mapping = _prepared_template(
        samples, prepared_system, atom_map, reference_index
    )
    _, node_positions = _target_atom_axes(samples)
    nodes = mapping[node_positions]
    initial = _coordinates_nm(template)[0]
    if not np.isfinite(initial).all():
        invalid("prepared_system", "finite coordinates")
    if not np.isfinite(centers).all():
        invalid("samples", "finite Cartesian restraint centers")

    chemical_state = _chemical_states(template, 1)[0]
    mechanics_state = msm.get(template, reference_chemical_state_index=True)
    if chemical_state is not None and chemical_state != mechanics_state:
        invalid(
            "prepared_system",
            "a structure whose assigned chemical state is the mechanics reference state",
        )
    projection = None
    initialization_nodes, initialization_centers = _initialization_targets(
        samples, mapping, nodes, centers
    )
    scope = "residue" if initialization == "residue" else interpolation_scope
    rigid_starts = None
    proposal_starts = None
    if rigid:
        rigid_starts = _rigid_initialization(samples, template, nodes, initial)
    elif initialization == "proposal":
        order = _proposal_atom_order(mapping, len(initial))
        proposal_starts = _coordinates_nm(samples.molecular_system)[:, order]
        if (
            proposal_starts.shape != (len(centers), *initial.shape)
            or not np.isfinite(proposal_starts).all()
        ):
            invalid(
                "samples", "finite complete proposal coordinates for each structure"
            )
    elif initialization != "previous":
        state = (
            chemical_state
            if scope == "component" and chemical_state is not None
            else "reference"
        )
        projection = prepare_projection(
            template,
            initialization_nodes,
            np.arange(len(initial)),
            scope,
            chemical_state=state,
        )

    mechanical_digest = None
    if openmm_system is None:
        forcefield = "AMBER14" if forcefield is None else forcefield
        constraints = "none" if constraints is None else constraints
        context = msm.convert(
            template,
            to_form="openmm.Context",
            forcefield=forcefield,
            implicit_solvent=implicit_solvent,
            constraints=constraints,
            non_bonded_method="no cutoff",
            platform=refinement_platform,
        )
    else:
        if prepared_system is None or not isinstance(openmm_system, openmm.System):
            invalid(
                "openmm_system", "an OpenMM System with a prepared_system and atom_map"
            )
        if (
            forcefield is not None
            or implicit_solvent is not None
            or constraints is not None
        ):
            invalid(
                "openmm_system",
                "a complete mechanical model supplied without forcefield or constraint settings",
            )
        if (
            openmm_system.getNumParticles() != len(initial)
            or openmm_system.usesPeriodicBoundaryConditions()
        ):
            invalid(
                "openmm_system",
                "one particle per prepared atom and isolated mechanics",
            )
        mechanical_digest = _mechanical_fingerprint(openmm_system)
        context = msm.convert(
            msm.copy(openmm_system),
            to_form="openmm.Context",
            coordinates=puw.quantity(initial[None], "nm"),
            platform=refinement_platform,
        )
    system = context.getSystem()
    if system.getNumParticles() != len(initial):
        invalid(
            "prepared_system",
            "one OpenMM particle per atom",
        )
    constraint_count = system.getNumConstraints()
    if max_restarts and not constraint_count:
        invalid("max_restarts", "a mechanical model with distance constraints")
    from openmm.unit import dalton

    mobile = [
        index
        for index in range(len(initial))
        if system.getParticleMass(index).value_in_unit(dalton) > 0
    ]
    if not mobile:
        invalid("prepared_system", "at least one mobile OpenMM particle")
    restraint = None
    if not independent or restraint_strength != 0:
        restraint = _attach_restraint(context, template, nodes, restraint_strength)

    structures = np.empty((len(centers), *initial.shape), dtype=float)
    energies = np.empty((len(centers), 3), dtype=float)
    parents = np.full(len(centers), -1, dtype=int)
    attempts = [[] for _ in centers] if constraint_count or history_stride else None

    def minimize_structure(index, start):
        structures[index], energies[index] = _minimize(
            context,
            restraint,
            start,
            centers[index],
            force_tolerance,
            max_iterations,
            mobile,
            attempts[index] if attempts is not None else None,
            max_restarts,
            history_stride,
        )

    if reference_index is None:
        branches = (range(len(centers)),)
    else:
        minimize_structure(
            reference_index,
            initial if proposal_starts is None else proposal_starts[reference_index],
        )
        branches = (
            range(reference_index - 1, -1, -1),
            range(reference_index + 1, len(centers)),
        )
    executed_engine = None
    for branch in branches:
        parent = reference_index
        for index in branch:
            start = initial if independent else structures[parent]
            if rigid_starts is not None:
                start = rigid_starts[index]
            elif proposal_starts is not None:
                start = proposal_starts[index]
            elif projection is not None:
                projected, engine = projection.apply(
                    start[initialization_nodes],
                    initialization_centers[index] - start[initialization_nodes],
                    start,
                    interpolation_engine,
                )
                start = start + projected
                executed_engine = engine or executed_engine
            if independent and (reference_index is not None or index > 0):
                context.reinitialize(preserveState=False)
            minimize_structure(index, start)
            if not independent:
                parents[index] = parent
            parent = index

    molecular_system = _trajectory(template, structures)
    expected = [chemical_state] * len(structures)
    if _chemical_states(molecular_system, len(structures)) != expected:
        msm.set(molecular_system, structure_chemical_state_index=expected)

    node_xyz = _coordinates_nm(molecular_system)[:, nodes]
    scale = np.sqrt(len(nodes))
    error = (
        np.linalg.norm((node_xyz - centers).reshape(len(structures), -1), axis=1)
        / scale
    )
    realized, off_subspace = None, None
    if modal:
        anchors = samples.reference_coordinates_nm[node_positions]
        basis = samples.mode_directions.reshape(len(samples.mode_indices), -1)
        moved = (node_xyz - anchors).reshape(len(structures), -1)
        fitted, _, rank, _ = np.linalg.lstsq(basis.T, moved.T, rcond=None)
        if rank != len(basis):
            invalid("samples", "independent mode directions on the restrained nodes")
        realized = puw.quantity(fitted.T, "nm")
        off_subspace = puw.quantity(
            np.linalg.norm(moved - fitted.T @ basis, axis=1) / scale, "nm"
        )
    energy, restraint_energy, force_rms = energies.T
    reports = None if attempts is None else [history[-1] for history in attempts]
    converged = (
        force_rms <= force_tolerance
        if not constraint_count
        else np.array([report["converged"] is True for report in reports])
    )
    methods = [
        "lbfgs",
        f"molsysmt:{msm.__version__}",
        f"openmm:{openmm.__version__}",
        *interpolation_references(executed_engine),
    ]
    if openmm.__version__.split(".", 1)[0] == "8":
        methods.append("openmm8")
    if (
        projection is not None
        and scope == "residue"
        and len(projection.anchor_targets) > len(initialization_nodes)
    ):
        methods.append("residue_extension")
    if (
        independent
        and modal
        and initialization == "residue"
        and restraint_strength == 0
    ):
        methods.extend(("anmd", "anmd_reference"))
    return RefinedModePath(
        molecular_system=molecular_system,
        targets=samples,
        atom_map=mapping,
        parent_structure_indices=parents,
        converged=converged,
        target_rms_error=puw.quantity(error, "nm"),
        realized_coefficients=realized,
        off_subspace_rms=off_subspace,
        force_field_energy=puw.quantity(energy, "kJ/mol"),
        restraint_energy=puw.quantity(restraint_energy, "kJ/mol"),
        force_rms=puw.quantity(force_rms, "kJ/mol/nm"),
        parameters={
            "initialization": initialization,
            **(
                {
                    "initialization_environment_atom_indices": initialization_nodes[
                        len(nodes) :
                    ].tolist()
                }
                if len(initialization_nodes) > len(nodes)
                else {}
            ),
            "independent": independent,
            "interpolation_scope": scope if projection is not None else None,
            "interpolation_engine": executed_engine,
            "forcefield": forcefield,
            "implicit_solvent": implicit_solvent,
            "constraints": constraints,
            "constraint_count": constraint_count,
            **(
                {"restraint_energy_route": force_group_route()}
                if restraint is not None
                else {}
            ),
            **(
                {"history_stride": history_stride} if history_stride is not None else {}
            ),
            **({"minimization_reports": reports} if reports is not None else {}),
            **(
                {
                    "max_restarts": max_restarts,
                    "preceding_minimization_reports": [
                        history[:-1] for history in attempts
                    ],
                }
                if max_restarts
                else {}
            ),
            "non_bonded_method": "no cutoff" if mechanical_digest is None else None,
            "openmm_system_sha256": mechanical_digest,
            "reference_structure_index": reference_index,
            "chemical_state_index": chemical_state,
            "mechanics_chemical_state_index": mechanics_state,
            "platform": context.getPlatform().getName(),
            "restraint_strength": {"value": restraint_strength, "unit": "kJ/mol/nm**2"},
            "force_tolerance": {"value": force_tolerance, "unit": "kJ/mol/nm"},
            "max_iterations": max_iterations,
        },
        attribution=record("refine_mode_path", methods),
    )
