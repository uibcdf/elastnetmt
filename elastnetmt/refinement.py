"""Restrained refinement of ordered, mapped elastic-network samples."""

import hashlib
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import compose_atom_maps
from ._private.arguments import invalid
from ._private.interpolation import interpolation_references, prepare_projection
from ._pyunitwizard import puw
from .dynamics import ConformationalPath, _trajectory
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

_SCHEMA = "elastnetmt.refined_mode_path@1"
_CARTESIAN_SCHEMA = "elastnetmt.refined_cartesian_path@1"
_AXES = ("atom_map", "parent_structure_indices", "converged")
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
}


@dataclass(frozen=True)
class RefinedModePath:
    """Minimized structures, their geometric targets and per-structure results.

    ``atom_map`` maps the sampled atom axis to the prepared atom axis and uses
    -1 for absent atoms. ``parent_structure_indices`` records the initialization
    order. It uses -1 at the common starting structure and at every structure
    in an independent run. Every finite result is retained, with
    ``converged`` indicating whether its force RMS reached the
    stated tolerance. Length diagnostics use the reference Cartesian axes.
    ``realized_coefficients`` and ``off_subspace_rms`` are available for
    fixed-basis mode traversals. They are ``None`` for adaptive paths.
    """

    molecular_system: object
    targets: ModeSamples | ConformationalPath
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

    def save(self, path):
        """Write a portable result with its geometric targets and refined structures."""
        adaptive = isinstance(self.targets, ConformationalPath)
        schema = _CARTESIAN_SCHEMA if adaptive else _SCHEMA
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


def _check_result(molecular_system, samples, arrays, parameters):
    root = _reference_index(samples)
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
    independent = parameters.get("independent", False)
    parents = np.full(count, -1, dtype=int)
    if not independent:
        parents[:root] = np.arange(1, root + 1)
        parents[root + 1 :] = np.arange(root, count - 1)
    if (
        type(independent) is not bool
        or not np.array_equal(arrays["parent_structure_indices"], parents)
        or arrays["parent_structure_indices"].dtype.kind not in "iu"
        or arrays["converged"].shape != (count,)
        or arrays["converged"].dtype.kind != "b"
        or parameters.get("reference_structure_index") != root
        or _chemical_states(molecular_system, count)
        != [parameters.get("chemical_state_index")] * count
    ):
        invalid(
            "path", "the reference, branch order and chemical state of the refinement"
        )
    adaptive = isinstance(samples, ConformationalPath)
    for name in _CARTESIAN_UNITS if adaptive else _UNITS:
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
    if adaptive:
        centers = _coordinates_nm(samples.molecular_system)
        measured = np.linalg.norm(xyz[:, mapping] - centers, axis=(1, 2)) / np.sqrt(
            len(mapping)
        )
        if not np.allclose(
            measured, arrays["target_rms_error"], rtol=1e-10, atol=1e-12
        ):
            invalid(
                "path",
                "target RMS errors consistent with the adaptive restraint centers",
            )


def _reference_index(samples):
    if isinstance(samples, ConformationalPath):
        if samples.join_structure_index is not None and not samples.converged:
            invalid(
                "samples",
                "a bidirectional path whose branches have met before refinement",
            )
        return 0
    if (
        not isinstance(samples, ModeSamples)
        or samples.parameters.get("design") != "traverse"
    ):
        invalid("samples", "an ordered result from traverse_modes or adaptive_anm")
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
            samples.molecular_system, structure_indices=reference_index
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


def _attach_restraint(context, template, nodes, strength, *, preserve_state=True):
    from molsysmt.third_party.openmm.forces import pin_atoms

    force = pin_atoms(
        template,
        selection=nodes,
        force_constant=puw.quantity(strength, "kJ/mol/nm**2"),
        pbc=False,
        return_force=True,
    )
    system = context.getSystem()
    if force.getGlobalParameterName(0) in context.getParameters():
        invalid(
            "openmm_system",
            "an unused OpenMM parameter name for the restraint strength",
        )
    occupied = {term.getForceGroup() for term in system.getForces()}
    group = next((group for group in range(31, -1, -1) if group not in occupied), None)
    if group is None:
        invalid("prepared_system", "an unused OpenMM force group for the restraints")
    force.setForceGroup(group)
    index = system.addForce(force)
    context.reinitialize(preserveState=preserve_state)
    # Bind through the actual OpenMM particle indices regardless of selection ordering.
    term = system.getForce(index)
    particles = [
        term.getParticleParameters(i)[0] for i in range(term.getNumParticles())
    ]
    positions = {particle: index for index, particle in enumerate(nodes)}
    if len(particles) != len(nodes) or set(particles) != set(nodes):
        invalid("atom_map", "an exact restraint-to-particle correspondence")
    return term, particles, [positions[particle] for particle in particles]


def _set_restraint_centers(context, restraint, centers):
    # The supported OpenMM call updates positions of existing restraints in place.
    term, particles, order = restraint
    for index, (particle, center) in enumerate(
        zip(particles, centers[order], strict=True)
    ):
        term.setParticleParameters(index, particle, center)
    term.updateParametersInContext(context)


def _mechanical_fingerprint(system):
    from openmm import XmlSerializer

    return hashlib.sha256(XmlSerializer.serialize(system).encode("utf-8")).hexdigest()


def _minimize(
    context, restraint, positions, centers, tolerance, max_iterations, mobile
):
    from openmm import LocalEnergyMinimizer

    msm.set(context, coordinates=puw.quantity(positions[None], "nm"))
    if restraint is not None:
        _set_restraint_centers(context, restraint, centers)
    LocalEnergyMinimizer.minimize(
        context, tolerance=tolerance, maxIterations=max_iterations
    )
    state = context.getState(getPositions=True, getEnergy=True, getForces=True)
    xyz = puw.get_value(state.getPositions(asNumpy=True), to_unit="nm")
    forces = puw.get_value(state.getForces(asNumpy=True), to_unit="kJ/mol/nm")[mobile]
    total = puw.get_value(state.getPotentialEnergy(), to_unit="kJ/mol")
    restraint_energy = 0.0
    if restraint is not None:
        group = restraint[0].getForceGroup()
        restrained = context.getState(
            getEnergy=True, groups={group}
        ).getPotentialEnergy()
        restraint_energy = puw.get_value(restrained, to_unit="kJ/mol")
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
    openmm_system=None,
    refinement_platform="CPU",
    force_tolerance="10 kJ/mol/nm",
    max_iterations=2000,
    skip_digestion=False,
):
    """Minimize an isolated prescribed or adaptive ANM path with positional restraints.

    Give the spring constant as an energy per squared length. Zero gives a
    free-minimization control with the same schedule and initialization.
    ``initialization`` chooses LinDelInt, translation by residue, or direct
    continuation from the previous minimized structure. Both branches start
    at the same minimized reference. The force field, topology and context
    are reused for the path. The appropriate time to prepare chemistry is
    before this operation.

    With ``independent=True``, initialize each target from the same prepared
    coordinates using LinDelInt or residue translation. Each structure is
    then minimized independently. Use residue translation and zero restraint
    strength for an ANMD-style minimization of a prescribed traversal.

    By default the sampled system supplies the prepared atom axis. To pass
    an explicitly prepared system, give a one-structure MolSysMT input in the
    same Cartesian axes and a source-to-prepared atom map on the sample's
    output atom axis. A MolSysMT atom map or its index vector is accepted.
    Each modeled atom must be represented once. Prepared atoms without a
    source participate in the mechanics and can receive interpolated movement.
    For an adaptive path on a node subset, supply the complete prepared
    system and a map from the path's node order to its prepared atoms. Use the
    archived adaptive structures as the restraint centers, beginning at
    structure 0. The result reports Cartesian target errors for both inputs
    and modal coefficients for prescribed traversals.
    Bidirectional adaptive paths require a converged join before refinement.

    MolSysMT builds the mechanics with AMBER14 by default. To use a model
    parameterized separately, supply ``prepared_system`` and an
    ``openmm_system`` with one particle per prepared atom in the same order,
    no periodic interactions and no distance constraints. The caller
    specifies this exact correspondence by supplying the two aligned inputs.
    The supplied model is copied and its XML fingerprint is recorded.

    Minimization uses the RMS of the Cartesian force components on mobile
    particles and a per-structure iteration cap. A finite result above the
    tolerance is retained as a flagged structure and remains the next
    starting point for its branch. Retain the restraints at each stored
    structure. The molecular result holds steady-state structural proposals.
    """
    import openmm

    if restraint_strength is None:
        invalid("restraint_strength", "an explicit nonnegative force constant")
    if independent and initialization == "previous":
        invalid("initialization", "lindelint or residue for independent refinement")
    reference_index = _reference_index(samples)
    adaptive = isinstance(samples, ConformationalPath)
    centers = _path_target_coordinates(samples)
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
    scope = "residue" if initialization == "residue" else interpolation_scope
    if initialization != "previous":
        state = (
            chemical_state
            if scope == "component" and chemical_state is not None
            else "reference"
        )
        projection = prepare_projection(
            template, nodes, np.arange(len(initial)), scope, chemical_state=state
        )

    mechanical_digest = None
    if openmm_system is None:
        forcefield = "AMBER14" if forcefield is None else forcefield
        context = msm.convert(
            template,
            to_form="openmm.Context",
            forcefield=forcefield,
            implicit_solvent=implicit_solvent,
            constraints="none",
            non_bonded_method="no cutoff",
            platform=refinement_platform,
        )
    else:
        if prepared_system is None or not isinstance(openmm_system, openmm.System):
            invalid(
                "openmm_system", "an OpenMM System with a prepared_system and atom_map"
            )
        if forcefield is not None or implicit_solvent is not None:
            invalid(
                "openmm_system",
                "a complete mechanical model supplied without forcefield settings",
            )
        if (
            openmm_system.getNumParticles() != len(initial)
            or openmm_system.getNumConstraints()
            or openmm_system.usesPeriodicBoundaryConditions()
        ):
            invalid(
                "openmm_system",
                "one particle per prepared atom and isolated, unconstrained mechanics",
            )
        mechanical_digest = _mechanical_fingerprint(openmm_system)
        context = msm.convert(
            msm.copy(openmm_system),
            to_form="openmm.Context",
            coordinates=puw.quantity(initial[None], "nm"),
            platform=refinement_platform,
        )
    system = context.getSystem()
    if system.getNumParticles() != len(initial) or system.getNumConstraints():
        invalid(
            "prepared_system",
            "one OpenMM particle per atom and unconstrained bond lengths",
        )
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
    structures[reference_index], energies[reference_index] = _minimize(
        context,
        restraint,
        initial,
        centers[reference_index],
        force_tolerance,
        max_iterations,
        mobile,
    )
    executed_engine = None
    for branch in (
        range(reference_index - 1, -1, -1),
        range(reference_index + 1, len(centers)),
    ):
        parent = reference_index
        for index in branch:
            start = initial if independent else structures[parent]
            if projection is not None:
                projected, engine = projection.apply(
                    start[nodes],
                    centers[index] - start[nodes],
                    start,
                    interpolation_engine,
                )
                start = start + projected
                executed_engine = engine or executed_engine
            if independent:
                context.reinitialize(preserveState=False)
            structures[index], energies[index] = _minimize(
                context,
                restraint,
                start,
                centers[index],
                force_tolerance,
                max_iterations,
                mobile,
            )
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
    if not adaptive:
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
        and len(projection.anchor_targets) > len(nodes)
    ):
        methods.append("residue_extension")
    if (
        independent
        and not adaptive
        and initialization == "residue"
        and restraint_strength == 0
    ):
        methods.extend(("anmd", "anmd_reference"))
    return RefinedModePath(
        molecular_system=molecular_system,
        targets=samples,
        atom_map=mapping,
        parent_structure_indices=parents,
        converged=force_rms <= force_tolerance,
        target_rms_error=puw.quantity(error, "nm"),
        realized_coefficients=realized,
        off_subspace_rms=off_subspace,
        force_field_energy=puw.quantity(energy, "kJ/mol"),
        restraint_energy=puw.quantity(restraint_energy, "kJ/mol"),
        force_rms=puw.quantity(force_rms, "kJ/mol/nm"),
        parameters={
            "initialization": initialization,
            "independent": independent,
            "interpolation_scope": scope if projection is not None else None,
            "interpolation_engine": executed_engine,
            "forcefield": forcefield,
            "implicit_solvent": implicit_solvent,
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
