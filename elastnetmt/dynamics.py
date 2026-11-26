"""Mode comparison and conformational exploration on explicit atom axes."""

from copy import deepcopy
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.arguments import invalid, length
from ._private.interpolation import interpolate_displacements
from ._private.low_modes import (
    SPARSE_SOLVER_NAMES,
    sparse_eigenpairs,
    sparse_solver_citations,
    validate_sparse_window,
)
from ._private.network_analysis import NetworkAnalysis, coordinates_axis
from ._private.smonitor import DegenerateNetworkError
from ._pyunitwizard import puw
from .model import AnisotropicNetworkModel, GaussianNetworkModel


@dataclass(frozen=True)
class ModeComparison:
    """Mode overlaps and basis-invariant similarity in a common Cartesian coordinate system."""

    overlaps: np.ndarray
    principal_cosines: np.ndarray
    rmsip: float
    first_atoms: np.ndarray
    second_atoms: np.ndarray
    attribution: dict


def _mode_columns(model, n_modes):
    model._solve()
    positive = np.flatnonzero(model._eigenvalues > 0)
    axis = positive if n_modes == "all" else positive[:n_modes]
    return model._eigenvectors[:, axis], model._eigenvalues[axis]


@arg_digest()
def compare_modes(model, other, *, nodes=None, other_nodes=None, n_modes=10):
    """Compare signed mode axes and their subspaces after caller-supplied alignment.

    With explicit node selections on both models, rows correspond in the
    declared order. Otherwise require the same source atom positions.
    RMSIP uses the smaller effective subspace dimension as denominator.
    """
    if (
        not isinstance(model, NetworkAnalysis)
        or not isinstance(other, NetworkAnalysis)
        or model._components != other._components
    ):
        invalid("other", "models with the same displacement dimension")
    left = model._axis(nodes)
    right = other._axis(
        other_nodes if other_nodes is not None else nodes, "other_nodes"
    )
    if len(left) != len(right):
        invalid("other_nodes", "one mapped position for each reference node")
    if other_nodes is None and not np.array_equal(
        model.atom_indices[left], other.atom_indices[right]
    ):
        invalid(
            "other_nodes", "an explicit node correspondence for different source axes"
        )
    components = model._components
    u = _mode_columns(model, n_modes)[0][coordinates_axis(left, components)]
    v = _mode_columns(other, n_modes)[0][coordinates_axis(right, components)]
    if u.shape[1] == 0 or v.shape[1] == 0:
        invalid("n_modes", "nonempty positive subspaces")
    unorm = np.linalg.norm(u, axis=0)
    vnorm = np.linalg.norm(v, axis=0)
    dot = u.T @ v
    scale = unorm[:, None] * vnorm
    overlaps = np.divide(dot, scale, out=np.full(dot.shape, np.nan), where=scale > 0)
    bases = []
    for vectors in (u, v):
        basis, values, _ = np.linalg.svd(vectors, full_matrices=False)
        tolerance = np.finfo(float).eps * max(vectors.shape) * values[0]
        bases.append(basis[:, values > tolerance])
    if any(basis.shape[1] == 0 for basis in bases):
        invalid("nodes", "mapped nodes with a nonzero mode projection on both models")
    principal = np.clip(np.linalg.svd(bases[0].T @ bases[1], compute_uv=False), 0, 1)
    return ModeComparison(
        overlaps,
        principal,
        float(np.sqrt(np.mean(principal**2))),
        model.atom_indices[left],
        other.atom_indices[right],
        record("compare_modes", [*model._citations(), *other._citations(), "signdy"]),
    )


@arg_digest()
def hinge_candidates(model, *, mode=0):
    """Return atoms near sign changes on the GNM contact graph for one mode.

    For each edge crossing between opposite signs, report the end with lower
    absolute amplitude. A node at an exact zero qualifies when contacting both
    signs. The result is invariant to a global mode sign flip.
    """
    if not isinstance(model, GaussianNetworkModel):
        invalid("model", "a GaussianNetworkModel for scalar hinge candidates")
    modes, _ = _mode_columns(model, "all")
    if mode >= modes.shape[1]:
        invalid("mode", f"an index smaller than {modes.shape[1]}")
    values = modes[:, mode]
    i, j = model._network.edges.T
    signs = np.sign(values)
    crossing = signs[i] * signs[j] < 0
    lower = np.where(np.abs(values[i]) <= np.abs(values[j]), i, j)[crossing]
    exact_zero = np.flatnonzero(
        (signs == 0) & (model.contacts @ (signs > 0)) & (model.contacts @ (signs < 0))
    )
    model._credit("hinge_candidates", "signdy")
    return model.atom_indices[np.union1d(lower, exact_zero)]


@dataclass(frozen=True)
class ConformationalPath:
    """Ordered MolSysMT structures with RMSD to the aligned target.

    The output atom axis maps to source_atoms in the reference system and
    target_atoms in the supplied endpoint. Parameters retain the source structure index
    and spring law used for the reconstructions.
    """

    molecular_system: object
    rmsd_to_target: object
    converged: bool
    reason: str
    source_atoms: np.ndarray
    target_atoms: np.ndarray
    parameters: dict
    attribution: dict


@dataclass(frozen=True)
class SampledConformations:
    """Sampled MolSysMT structures with generations, parent indices and RNG seed.

    atom_indices maps the output atoms to the source. Parameters record the
    source structure index and the positions of the modeled nodes on the output axis.
    """

    molecular_system: object
    generations: np.ndarray
    parents: np.ndarray
    seed: int
    atom_indices: np.ndarray
    parameters: dict
    attribution: dict


def _prepare_reassembly(model):
    if (
        not isinstance(model, AnisotropicNetworkModel)
        or model._network.periodic
        or type(model) is not AnisotropicNetworkModel
    ):
        invalid("model", "an ordinary isolated ANM for adaptive reassembly")
    if callable(model.spring):
        invalid("spring", "a built-in spring law for conformational reassembly")
    source_atoms = model.atom_indices
    # Native extraction retains ascending source atom order.
    order = np.argsort(source_atoms)
    working = msm.extract(
        model.molecular_system, selection=source_atoms[order], structure_indices=0
    )
    if not np.array_equal(source_atoms, source_atoms[order]):
        working = msm.permute_atoms(working, np.argsort(order))
    spring = model.spring
    source_frame = model._input_structure_index
    context = model._network.spring_context
    if context is not None:
        spring = context.on_atom_axis(source_atoms, source_frame)
        parameters = deepcopy(spring.parameters)
    else:
        parameters = model.spring_parameters
    return working, spring, {"source_frame": source_frame, "spring": parameters}


class _LocalModes:
    """Workspace, settings and attribution for solves on one modeled node axis."""

    def __init__(self, model, n_modes, sparse, eigen_tolerance, max_iterations):
        if sparse:
            validate_sparse_window(model, n_modes)
        self.n_modes = n_modes
        self.sparse = sparse
        self.eigen_tolerance = eigen_tolerance
        self.max_iterations = max_iterations
        self.rebuilt = None
        self.solver = None
        self.solves = 0
        self.methods = set()
        self.orderings = set()

    def solve(self, rebuilt):
        if self.sparse:
            result = sparse_eigenpairs(
                rebuilt, self.n_modes, self.eigen_tolerance, self.max_iterations
            )
            solver, ordering = result["solver"], result["ordering"]
            self.solver = SPARSE_SOLVER_NAMES[solver]
            self.orderings.add(ordering)
            self.methods.update(sparse_solver_citations(solver, ordering))
            modes, values = result["vectors"], result["eigenvalues"]
        else:
            modes, values = _mode_columns(rebuilt, self.n_modes)
            self.solver = rebuilt.solver_used
        self.solves += 1
        return modes, values

    def parameters(self):
        parameters = {
            "n_modes": self.n_modes,
            "spectral_solver": self.solver,
            "spectral_solves": self.solves,
        }
        if self.sparse:
            parameters.update(
                eigen_tolerance=self.eigen_tolerance,
                max_iterations=self.max_iterations,
                factor_orderings=sorted(self.orderings),
            )
        return parameters


def _modes_at_coordinates(model, working, coordinates, spring, spectrum):
    rebuilt = spectrum.rebuilt
    system = working if rebuilt is None else rebuilt.molecular_system
    msm.set(system, element="atom", coordinates=puw.quantity(coordinates[None], "nm"))
    with _without_tracking():
        if rebuilt is None:
            rebuilt = spectrum.rebuilt = AnisotropicNetworkModel(
                system,
                selection="all",
                cutoff=model.cutoff,
                pbc=False,
                spring=spring,
            )
        else:
            rebuilt.calculate_contacts()
        return spectrum.solve(rebuilt)


def _trajectory(working, coordinates):
    result = msm.remove(working, structure_indices=0, in_place=False)
    msm.append_structures(result, puw.quantity(np.asarray(coordinates), "nm"))
    return result


def _rms(displacement):
    return float(np.linalg.norm(displacement) / np.sqrt(len(displacement)))


def _positive_length(value, name):
    value = puw.get_value(length(value, name), to_unit="nm")
    if value <= 0:
        invalid(name, "a positive length")
    return float(value)


@signal(tags=["enm", "path"])
@arg_digest()
def adaptive_anm(
    model,
    target,
    *,
    target_selection=None,
    n_modes=20,
    step_size="0.5 angstrom",
    tolerance="0.1 angstrom",
    max_steps=100,
    sparse=False,
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Follow soft-mode projections toward an atom-mapped target.

    This one-sided adaptive ANM rebuilds the network after each accepted
    step. Target atom positions are mapped in the declared order and aligned
    to the reference with MolSysMT. Output contains every accepted structure and
    a termination reason. Model output contains the selected node atoms.
    Peptide paths and DSSP assignments are fixed to the original model's
    topology and selected structure. Contact distances are evaluated at each step.
    With sparse=True each rebuilt network uses the certified Rust partial
    eigensolver with the given eigen_tolerance and max_iterations. It needs a
    finite cutoff and a mode window that contains its terminal eigenvalue cluster.
    """
    working, spring, provenance = _prepare_reassembly(model)
    spectrum = _LocalModes(model, n_modes, sparse, eigen_tolerance, max_iterations)
    step_nm = _positive_length(step_size, "step_size")
    tolerance_nm = _positive_length(tolerance, "tolerance")
    target = msm.convert(target, to_form="molsysmt.MolSys", structure_indices=0)
    query = "all" if target_selection is None else target_selection
    selected = msm.select(target, selection=query, syntax=model._input_syntax)
    if len(selected) != model.n_nodes:
        invalid(
            "target_selection", "one target atom per source node in corresponding order"
        )
    if target_selection is None and not msm.compare(
        working,
        target,
        atom_name=True,
        group_id=True,
        chain_id=True,
    ):
        invalid(
            "target_selection", "an explicit correspondence for different atom labels"
        )
    aligned = msm.structure.least_rmsd_fit(
        target,
        selection_fit=selected,
        reference_molecular_system=working,
        reference_selection_fit="all",
        structure_indices=0,
        in_place=False,
        precision="double",
    )
    endpoint = puw.get_value(
        msm.get(aligned, element="atom", selection=selected, coordinates=True)[0],
        to_unit="nm",
    )
    current = model._coordinates().copy()
    structures = [current]
    separations = [_rms(endpoint - current)]
    reason = "maximum_steps"
    for _ in range(max_steps):
        if separations[-1] <= tolerance_nm:
            break
        try:
            modes, _ = _modes_at_coordinates(model, working, current, spring, spectrum)
        except DegenerateNetworkError:
            reason = "underconstrained_network"
            break
        shift = (modes @ (modes.T @ (endpoint - current).ravel())).reshape(
            current.shape
        )
        size = _rms(shift)
        if size <= np.finfo(float).eps * max(1, separations[-1]):
            reason = "no_projected_progress"
            break
        candidate = current + shift * min(1, step_nm / size)
        distance = _rms(endpoint - candidate)
        if distance >= separations[-1]:
            reason = "no_projected_progress"
            break
        structures.append(candidate)
        separations.append(distance)
        current = candidate
    converged = separations[-1] <= tolerance_nm
    return ConformationalPath(
        _trajectory(working, structures),
        puw.quantity(separations, "nm"),
        converged,
        "converged" if converged else reason,
        model.atom_indices.copy(),
        np.asarray(selected),
        {
            **provenance,
            **spectrum.parameters(),
            "max_steps": max_steps,
            "step_size": {"value": step_nm, "unit": "nm"},
            "tolerance": {"value": tolerance_nm, "unit": "nm"},
        },
        model._credit("adaptive_anm", "adaptive", *sorted(spectrum.methods)),
    )


def _conformer_target(model, working, selection):
    if selection is None:
        return working, model.atom_indices, np.arange(model.n_nodes)
    indices = np.unique(
        msm.select(
            model.molecular_system, selection=selection, syntax=model._input_syntax
        )
    )
    if not np.isin(model.atom_indices, indices).all():
        invalid("output_selection", "a target containing every model node")
    target = msm.extract(model.molecular_system, selection=indices, structure_indices=0)
    return target, indices, np.searchsorted(indices, model.atom_indices)


def _refine_frame(template, candidate, refine, platform):
    conformation = _trajectory(template, [candidate])
    if refine == "molsysmt":
        refined = msm.molecular_mechanics.potential_energy_minimization(
            conformation,
            platform=platform,
        )
    else:
        refined = refine(conformation)
    if msm.get(refined, n_structures=True) != 1 or not msm.compare(
        template,
        refined,
        atom_id=True,
        atom_name=True,
        group_id=True,
        chain_index=True,
    ):
        invalid("refine", "one structure preserving the mapped atom axis")
    moved = puw.get_value(
        msm.get(
            refined,
            element="atom",
            structure_indices=0,
            coordinates=True,
        )[0],
        to_unit="nm",
    )
    if moved.shape != candidate.shape or not np.isfinite(moved).all():
        invalid("refine", "a finite mapped conformation")
    return moved


@signal(tags=["enm", "sampling"])
@arg_digest()
def sample_conformations(
    model,
    *,
    n_modes=3,
    generations=2,
    samples_per_parent=8,
    max_parents=8,
    amplitude="1 angstrom",
    cluster_radius="0.3 angstrom",
    seed=0,
    refine=None,
    output_selection=None,
    refinement_platform="CPU",
    interpolation_engine="vectorized",
    sparse=False,
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Sample and cluster weighted combinations of local ANM modes.

    Each generation samples every retained parent. In the common reference
    structure, select representatives by RMSD leader clustering. Random modal
    coefficients have variance inverse to eigenvalue, then each draw is
    normalized to the requested RMS displacement. Optional refinement takes
    and returns a mapped MolSysMT system. Set output_selection="all" to
    interpolate onto all source atoms. Select refine="molsysmt" to minimize
    each prepared candidate through MolSysMT with its configured force field.
    The source needs compatible atomistic topology and chemical parameters.
    Clustering remains on the ENM node axis for both output resolutions.
    Rebuilt networks retain the source peptide paths and DSSP assignments
    while evaluating contact geometry on each retained parent structure.
    With sparse=True use the certified Rust partial eigensolver on each parent.
    The cutoff must be finite and the requested window must contain its terminal
    eigenvalue cluster. A seed reproduces draws with the same eigensolver.
    """
    working, spring, provenance = _prepare_reassembly(model)
    spectrum = _LocalModes(model, n_modes, sparse, eigen_tolerance, max_iterations)
    if refine is not None and refine != "molsysmt" and not callable(refine):
        invalid("refine", "None, molsysmt or a callable")
    amplitude_nm = _positive_length(amplitude, "amplitude")
    radius = _positive_length(cluster_radius, "cluster_radius")
    rng = np.random.default_rng(seed)
    target, target_indices, node_positions = _conformer_target(
        model, working, output_selection
    )
    structures = [
        np.array(
            puw.get_value(
                msm.get(
                    target,
                    element="atom",
                    structure_indices=0,
                    coordinates=True,
                )[0],
                to_unit="nm",
            ),
            copy=True,
        )
    ]
    resolved_engine = None
    parent_ids = [0]
    lineage = [-1]
    generation_ids = [0]
    for generation in range(1, generations + 1):
        batch = []
        for parent in parent_ids:
            parent_structure = structures[parent]
            coordinates = parent_structure[node_positions]
            modes, values = _modes_at_coordinates(
                model, working, coordinates, spring, spectrum
            )
            for _ in range(samples_per_parent):
                coefficients = rng.normal(size=len(values)) / np.sqrt(values)
                shift = (modes @ coefficients).reshape(coordinates.shape)
                size = _rms(shift)
                if size == 0:
                    continue
                displacement = shift * (amplitude_nm / size)
                if len(target_indices) == model.n_nodes:
                    candidate = parent_structure.copy()
                    candidate[node_positions] = coordinates + displacement
                else:
                    all_displacements, resolved_engine = interpolate_displacements(
                        coordinates,
                        displacement,
                        parent_structure,
                        interpolation_engine,
                    )
                    all_displacements = np.array(all_displacements, dtype=float)
                    all_displacements[node_positions] = displacement
                    candidate = parent_structure + all_displacements
                if refine is not None:
                    candidate = _refine_frame(
                        target, candidate, refine, refinement_platform
                    )
                batch.append((parent, candidate))
        parent_ids = []
        for index in rng.permutation(len(batch)):
            parent, candidate = batch[index]
            if any(
                _rms(candidate[node_positions] - structures[accepted][node_positions])
                <= radius
                for accepted in parent_ids
            ):
                continue
            parent_ids.append(len(structures))
            structures.append(candidate)
            lineage.append(parent)
            generation_ids.append(generation)
            if len(parent_ids) >= max_parents:
                break
        if not parent_ids:
            break
    return SampledConformations(
        _trajectory(target, structures),
        np.asarray(generation_ids),
        np.asarray(lineage),
        seed,
        target_indices.copy(),
        {
            **provenance,
            **spectrum.parameters(),
            "generations": generations,
            "samples_per_parent": samples_per_parent,
            "max_parents": max_parents,
            "amplitude": {"value": amplitude_nm, "unit": "nm"},
            "cluster_radius": {"value": radius, "unit": "nm"},
            "node_indices_on_output": node_positions.tolist(),
            "interpolation_engine": resolved_engine,
            "refinement": getattr(refine, "__qualname__", type(refine).__name__)
            if callable(refine)
            else refine,
            "refinement_platform": refinement_platform
            if refine == "molsysmt"
            else None,
        },
        model._credit("sample_conformations", "clustenm", *sorted(spectrum.methods)),
    )
