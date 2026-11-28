"""Mode comparison and conformational exploration on explicit atom axes."""

from copy import deepcopy
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import (
    _chemical_states,
    _coordinates_nm,
    atom_axis,
    check_rigid_block_axes,
    read_snapshot_archive,
    write_snapshot_archive,
)
from ._private.arguments import invalid, length
from ._private.interpolation import interpolation_references, prepare_projection
from ._private.low_modes import (
    SPARSE_SOLVER_NAMES,
    sparse_eigenpairs,
    sparse_solver_citations,
    validate_sparse_window,
)
from ._private.network_analysis import NetworkAnalysis, ReducedNetwork, coordinates_axis
from ._private.rigid_sampling import output_blocks, rigid_coordinates
from ._private.smonitor import DegenerateNetworkError
from ._pyunitwizard import puw
from .model import AnisotropicNetworkModel, GaussianNetworkModel
from .variants import (
    BlockNetwork,
    GeneralizedAnisotropicNetworkModel,
    ImplicitMembraneANM,
    TensorialNetworkModel,
    _anm_reassembly_options,
    rigid_blocks,
)

_LOCAL_ANM_TYPES = (
    AnisotropicNetworkModel,
    GeneralizedAnisotropicNetworkModel,
    TensorialNetworkModel,
    ImplicitMembraneANM,
)
_ENSEMBLE_SCHEMA = "elastnetmt.sampled_conformations@1"
_ENSEMBLE_AXES = ("atom_indices", "generations", "parents")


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

    @property
    def structure_indices(self):
        """Positions of the sampled structures in the result system."""
        return np.arange(len(self.parents))

    @property
    def node_atom_indices(self):
        """Modeled atoms on the source axis, in model order."""
        return self.atom_indices[self.parameters["node_indices_on_output"]]

    def save(self, path):
        """Write a new NPZ archive with structures, lineage and attribution."""
        _check_ensemble_archive(self)
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": _ENSEMBLE_SCHEMA,
                "seed": self.seed,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _ENSEMBLE_AXES},
        )

    @classmethod
    def load(cls, path):
        """Reopen a mapped ensemble and its recorded lineage from an archive."""
        system, axes, metadata = read_snapshot_archive(
            path, _ENSEMBLE_SCHEMA, _ENSEMBLE_AXES
        )
        result = cls(
            system,
            **axes,
            seed=metadata.get("seed"),
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )
        _check_ensemble_archive(result)
        return result


def _check_ensemble_archive(result):
    params = result.parameters
    if not isinstance(params, dict) or not isinstance(result.attribution, dict):
        invalid("path", "ensemble parameters and detached attribution")
    source_count = params.get("source_atom_count")
    structure_index = params.get("source_structure_index")
    if (
        type(result.seed) is not int
        or result.seed < 0
        or type(source_count) is not int
        or source_count <= 0
        or type(structure_index) is not int
        or structure_index < 0
        or params.get("source_frame") != structure_index
    ):
        invalid("path", "the seed, source structure index and atom count")
    atoms = atom_axis(result.atom_indices, source_count)
    nodes = atom_axis(params.get("node_indices_on_output"), len(atoms))
    parents, generations = np.asarray(result.parents), np.asarray(result.generations)
    count = parents.size
    if (
        not count
        or parents.shape != (count,)
        or generations.shape != (count,)
        or parents.dtype.kind not in "iu"
        or generations.dtype.kind not in "iu"
        or parents[0] != -1
        or generations[0] != 0
        or np.any(generations[1:] <= 0)
        or np.any(generations >= count)
        or np.any(generations[1:] < generations[:-1])
        or np.any(parents[1:] < 0)
        or np.any(parents[1:] >= np.arange(1, count))
        or np.any(generations[parents[1:]] + 1 != generations[1:])
    ):
        invalid(
            "path",
            "a lineage with one reference and parents in the previous generation",
        )
    requested = params.get("generations")
    if type(requested) is not int or requested < 1 or generations[-1] > requested:
        invalid("path", "sampled generations within the recorded run bounds")
    cutoff = params.get("cutoff")
    lengths = ("amplitude", "cluster_radius")
    if cutoff != {"kind": "all_pairs"}:
        lengths += ("cutoff",)
    for name in lengths:
        quantity = params.get(name)
        value = quantity.get("value") if isinstance(quantity, dict) else None
        if (
            type(value) not in (int, float)
            or not 0 < value < float("inf")
            or quantity.get("unit") != "nm"
        ):
            invalid("path", f"a finite positive {name} in nm")

    if "relaxation" in params:
        relaxation = params["relaxation"]
        if not isinstance(relaxation, dict):
            invalid("path", "the source and environment atom maps of VSA")
        full = atom_axis(relaxation.get("source_node_atom_indices"), source_count)
        environment = atom_axis(
            relaxation.get("environment_atom_indices"), source_count, allow_empty=True
        )
        recovered = atom_axis(
            relaxation.get("recovered_environment_atom_indices"),
            source_count,
            allow_empty=True,
        )
        if (
            not np.isin(atoms[nodes], full).all()
            or not np.array_equal(environment, full[~np.isin(full, atoms[nodes])])
            or not np.array_equal(recovered, environment[np.isin(environment, atoms)])
        ):
            invalid("path", "consistent VSA retained and recovered atoms")
        source_masses = relaxation.get("source_masses")
        modal_masses = relaxation.get("modal_masses")
        if source_masses is not None:
            if not isinstance(source_masses, dict) or source_masses.get("unit") not in (
                "dalton",
                "dimensionless",
            ):
                invalid("path", "VSA source masses in dalton or relative mass units")
            weights = source_masses.get("value")
            if (
                not isinstance(weights, list)
                or len(weights) != len(full)
                or any(
                    type(weight) not in (int, float) or not 0 < weight < float("inf")
                    for weight in weights
                )
            ):
                invalid("path", "one positive VSA mass per source node")
        if modal_masses is not None:
            if (
                not isinstance(modal_masses, dict)
                or source_masses is None
                or modal_masses.get("unit") != source_masses["unit"]
            ):
                invalid("path", "VSA modal masses in the recorded source mass units")
            solved = atom_axis(modal_masses.get("structure_indices"), count)
            values = modal_masses.get("value")
            if (
                not isinstance(values, list)
                or len(values) != len(solved)
                or any(
                    not isinstance(row, list)
                    or not row
                    or any(
                        type(mass) not in (int, float) or not 0 < mass < float("inf")
                        for mass in row
                    )
                    for row in values
                )
            ):
                invalid("path", "positive modal masses on the recorded parent axis")

    if params.get("reconstruction") == "rigid_blocks":
        check_rigid_block_axes(
            params.get("rigid_blocks"),
            params.get("rigid_block_indices_on_output"),
            nodes,
            len(atoms),
        )

    xyz = _coordinates_nm(result.molecular_system)
    if xyz.shape != (count, len(atoms), 3) or not np.isfinite(xyz).all():
        invalid(
            "path", "finite molecular structures on the saved atom and lineage axes"
        )
    state = params.get("source_chemical_state_index")
    if (
        state is not None and (type(state) is not int or state < 0)
    ) or _chemical_states(result.molecular_system, count) != [state] * count:
        invalid("path", "the recorded chemical state for every sampled structure")


def _modeled_structure(model, source_atoms=None):
    if source_atoms is None:
        source_atoms = model.atom_indices
    # Native extraction retains ascending source atom order.
    order = np.argsort(source_atoms)
    working = msm.extract(
        model.molecular_system, selection=source_atoms[order], structure_indices=0
    )
    if not np.array_equal(source_atoms, source_atoms[order]):
        working = msm.permute_atoms(working, np.argsort(order))
    return working


@dataclass
class _AnmReassembly:
    system: object
    model_type: type
    options: dict
    blocks: dict | None = None
    reduction_axis: np.ndarray | None = None
    masses: object = None
    rebuilt: object = None

    def at_coordinates(self, coordinates):
        system = self.system if self.rebuilt is None else self.rebuilt.molecular_system
        msm.set(
            system,
            element="atom",
            selection=self.options["selection"],
            coordinates=puw.quantity(coordinates[None], "nm"),
        )
        if self.rebuilt is None:
            self.rebuilt = self.model_type(system, **self.options)
        else:
            self.rebuilt.calculate_contacts()
        if self.blocks is not None:
            return rigid_blocks(self.rebuilt, self.blocks)
        if self.reduction_axis is not None:
            return self.rebuilt.reduce(
                self.reduction_axis, masses=self.masses, retain_environment=True
            )
        return self.rebuilt


def _prepare_reassembly(model, *, sampling=False):
    model_type = type(model)
    blocks, reduction_axis, masses = None, None, None
    source_atoms = getattr(model, "atom_indices", None)
    if (
        sampling
        and model_type in (BlockNetwork, ReducedNetwork)
        and model._components == 3
    ):
        if model_type is BlockNetwork:
            if not model._block_axes:
                invalid("model", "an RTB partition from rigid_blocks for reassembly")
            blocks = dict(zip(model.blocks, model._block_axes, strict=True))
        else:
            reduction_axis = model._source_positions
            source_atoms = model._source_atom_indices
            if model.mass_matrix is not None:
                mass_record = model._source_masses
                if mass_record is None:
                    invalid(
                        "model",
                        "source-node masses from reduce for mass-aware VSA reassembly",
                    )
                masses = (
                    np.asarray(mass_record["value"])
                    if mass_record["unit"] == "dimensionless"
                    else puw.quantity(mass_record["value"], mass_record["unit"])
                )
        model_type = model._source_model_type
        options = model._source_options.copy()
    else:
        options = _anm_reassembly_options(model)
    if model_type not in _LOCAL_ANM_TYPES or model._network.periodic:
        invalid(
            "model",
            "an isolated ANM, RTB or direct Cartesian VSA from a supported ANM for reassembly"
            if sampling
            else "a supported isolated ANM variant for adaptive reassembly",
        )
    if callable(model.spring):
        invalid("spring", "a built-in spring law for conformational reassembly")
    working = _modeled_structure(model)
    system = working
    selection = "all"
    spring_atom_axis = source_atoms
    if model_type is TensorialNetworkModel:
        # Twist quartets follow assigned peptide bonds, including the unmodeled C and N atoms.
        system = msm.copy(model.molecular_system)
        selection = f"atom_index in {source_atoms.tolist()}"
        spring_atom_axis = np.arange(msm.get(system, n_atoms=True))
    elif reduction_axis is not None:
        system = _modeled_structure(model, source_atoms)
    spring = model.spring
    source_frame = model._input_structure_index
    context = model._network.spring_context
    if context is not None:
        spring = context.on_atom_axis(spring_atom_axis, source_frame)
        parameters = deepcopy(spring.parameters)
    else:
        parameters = model.spring_parameters
    options.update(
        selection=selection, cutoff=model._network.cutoff, pbc=False, spring=spring
    )
    return (
        working,
        _AnmReassembly(system, model_type, options, blocks, reduction_axis, masses),
        {
            "source_frame": source_frame,
            "spring": parameters,
            "local_model_type": model_type.__name__,
        },
    )


class _LocalModes:
    """Workspace, settings and attribution for solves on one modeled node axis."""

    def __init__(
        self,
        model,
        n_modes,
        sparse,
        eigen_tolerance,
        max_iterations,
        *,
        mode_indices=None,
    ):
        if mode_indices is not None:
            n_modes = max(mode_indices) + 1
            if n_modes > 3 * model.n_nodes:
                invalid("mode_indices", "indices within the positive mode spectrum")
        if sparse:
            if type(model) is not AnisotropicNetworkModel:
                invalid("sparse", "the dense eigensolver for ANM variants, RTB and VSA")
            validate_sparse_window(model, n_modes)
        self.n_modes = n_modes
        self.mode_indices = mode_indices
        self.sparse = sparse
        self.eigen_tolerance = eigen_tolerance
        self.max_iterations = max_iterations
        self.reference_settings = {}
        self.solver = None
        self.solves = 0
        self.methods = set()
        self.orderings = set()

    def at_coordinates(self, reassembly, coordinates):
        with _without_tracking():
            rebuilt = reassembly.at_coordinates(coordinates)
            if not self.solves and reassembly.model_type is not AnisotropicNetworkModel:
                metadata = reassembly.rebuilt._model_metadata()
                self.reference_settings = {
                    key: metadata[key]
                    for key in ("internal_terms", "tensorial", "membrane")
                    if key in metadata
                }
            return rebuilt, self.solve(rebuilt)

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
            self.solver = (
                "Faer" if isinstance(rebuilt, ReducedNetwork) else rebuilt.solver_used
            )
        self.solves += 1
        if self.mode_indices is not None:
            if len(values) < self.n_modes:
                invalid(
                    "mode_indices",
                    f"indices smaller than {len(values)} on every parent",
                )
            return modes[:, self.mode_indices], values[list(self.mode_indices)]
        return modes, values

    def parameters(self):
        parameters = {
            "n_modes": self.n_modes,
            "spectral_solver": self.solver,
            "spectral_solves": self.solves,
            **self.reference_settings,
        }
        if self.mode_indices is not None:
            parameters["mode_indices"] = list(self.mode_indices)
        if self.sparse:
            parameters.update(
                eigen_tolerance=self.eigen_tolerance,
                max_iterations=self.max_iterations,
                factor_orderings=sorted(self.orderings),
            )
        return parameters


def _source_chemical_state(molecular_system):
    return _chemical_states(molecular_system, 1)[0]


def _trajectory(working, coordinates):
    chemical_state = _source_chemical_state(working)
    result = msm.remove(working, structure_indices=0, in_place=False)
    msm.append_structures(result, puw.quantity(np.asarray(coordinates), "nm"))
    expected = [chemical_state] * len(coordinates)
    if _chemical_states(result, len(coordinates)) != expected:
        msm.set(result, structure_chemical_state_index=expected)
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
    step. MolSysMT aligns the mapped target to the reference for rotationally
    invariant models. For an oriented membrane slab, both inputs must use the
    same slab coordinate system and the target is used in those axes. Output
    contains every accepted structure and
    a termination reason. Model output contains the selected node atoms.
    Peptide paths and DSSP assignments are fixed to the original model's
    topology and selected structure. Contact distances are evaluated at each step.
    Ordered harmonic terms, tensorial twist and bending, and implicit membrane
    parameters follow the source model. With sparse=True each rebuilt ordinary
    ANM uses the certified Rust partial
    eigensolver with the given eigen_tolerance and max_iterations. It needs a
    finite cutoff and a mode window that contains its terminal eigenvalue cluster.
    """
    working, reassembly, provenance = _prepare_reassembly(model)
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
    if not model._fixed_orientation:
        target = msm.structure.least_rmsd_fit(
            target,
            selection_fit=selected,
            reference_molecular_system=working,
            reference_selection_fit="all",
            structure_indices=0,
            in_place=False,
            precision="double",
        )
    endpoint = puw.get_value(
        msm.get(target, element="atom", selection=selected, coordinates=True)[0],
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
            _, (modes, _) = spectrum.at_coordinates(reassembly, current)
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
            "alignment": "reference_cartesian"
            if model._fixed_orientation
            else "least_rmsd",
            "max_steps": max_steps,
            "step_size": {"value": step_nm, "unit": "nm"},
            "tolerance": {"value": tolerance_nm, "unit": "nm"},
        },
        model._credit("adaptive_anm", "adaptive", *sorted(spectrum.methods)),
    )


def _conformer_target(model, working, selection):
    if selection is None:
        if working is None:
            working = _modeled_structure(model)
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


def _average_linkage_representatives(batch, node_positions, radius, maximum):
    """Choose medoids by descending cluster size, breaking ties by proposal order."""
    if len(batch) < 2:
        return range(len(batch))
    nodes = np.stack([candidate[node_positions].ravel() for _, candidate in batch])
    distances = pdist(nodes) / np.sqrt(len(node_positions))
    hierarchy = linkage(distances, method="average")
    labels = fcluster(hierarchy, radius, criterion="distance")
    members = [np.flatnonzero(labels == label) for label in np.unique(labels)]
    members.sort(key=lambda indices: (-len(indices), indices[0]))
    matrix = squareform(distances)
    return [
        indices[np.argmin(matrix[np.ix_(indices, indices)].sum(axis=1))]
        for indices in members[:maximum]
    ]


def _leader_representatives(batch, order, node_positions, radius, maximum):
    representatives = []
    selected_nodes = []
    for index in order:
        candidate = batch[index][1][node_positions]
        if any(_rms(candidate - previous) <= radius for previous in selected_nodes):
            continue
        representatives.append(index)
        selected_nodes.append(candidate)
        if len(representatives) == maximum:
            break
    return representatives


@signal(tags=["enm", "sampling"])
@arg_digest()
def sample_conformations(
    model,
    *,
    n_modes=3,
    mode_indices=None,
    relative_coefficients=None,
    generations=2,
    samples_per_parent=8,
    max_parents=8,
    amplitude="1 angstrom",
    cluster_radius="0.3 angstrom",
    clustering="leader",
    seed=0,
    refine=None,
    output_selection=None,
    refinement_platform="CPU",
    interpolation_engine="vectorized",
    interpolation_scope="global",
    sparse=False,
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Sample and cluster weighted combinations of local ANM, RTB or VSA modes.

    Each generation samples every retained parent. In the common reference
    axes, select representatives by RMSD with ``clustering='leader'`` or
    ``'average'``. Average linkage keeps actual proposals as medoids and
    favors larger clusters if capped by ``max_parents``. The pairwise
    distances for average linkage require quadratic memory in the number
    of proposals per generation. Random modal coefficients have variance
    inverse to eigenvalue before each draw is normalized to the requested
    RMS displacement. ``mode_indices`` selects up to three zero-based ranks
    on each parent's positive spectrum and supersedes ``n_modes``. The
    rank is evaluated independently at each parent. To enumerate fixed signed
    mixtures, supply ``relative_coefficients`` with one nonzero row per
    proposal and one column per explicit mode index. This replaces random
    draws and ``samples_per_parent``. For these mixtures, the largest absolute
    Cartesian component fixes each eigenvector's sign at each parent.
    Optional refinement takes
    and returns a mapped MolSysMT system. Set output_selection="all" to
    interpolate onto all source atoms. Set interpolation_scope="chain" or
    "component" to interpolate within MolSysMT groups and hold groups without
    anchors fixed during projection. Select refine="molsysmt" to minimize
    each prepared candidate through MolSysMT with its configured force field.
    The source needs compatible atomistic topology and chemical parameters.
    Clustering remains on the ENM node axis for both output resolutions.
    Generalized, tensorial and implicit membrane ANM rebuild their own
    operators. Tensorial twist follows the original covalent topology.
    With RTB, partition an eligible base model with ``rigid_blocks``. Its
    basis is rebuilt at each parent. Amplitude sets the tangent RMS, then finite
    rotations and translations preserve each block's internal distances.
    Optional post-proposal refinement can change those distances.
    A direct Cartesian VSA reduction rebuilds its full source network and
    relaxes the environment at each parent. This uses every source node even
    if only retained nodes are returned. A refinement callback receives the
    union of the output atoms and the full network nodes. For mass-aware VSA,
    random draws use the mass-normalized eigenvectors and fixed mixtures apply
    weights to directions of unit Cartesian nodal RMS.
    Rebuilt networks retain the source peptide paths and DSSP assignments
    while evaluating contact geometry on each retained parent structure.
    With sparse=True use the certified Rust partial eigensolver on each
    ordinary ANM parent.
    The cutoff must be finite and the requested window must contain its terminal
    eigenvalue cluster. A seed reproduces draws with the same eigensolver.
    """
    working, reassembly, provenance = _prepare_reassembly(model, sampling=True)
    rigid = type(model) is BlockNetwork
    reduced = type(model) is ReducedNetwork
    fixed_draws = None
    if relative_coefficients is not None:
        if (
            mode_indices is None
            or relative_coefficients.shape[1] != len(mode_indices)
            or not np.any(relative_coefficients, axis=1).all()
        ):
            invalid(
                "relative_coefficients",
                "nonzero rows with one column per explicit mode index",
            )
        samples_per_parent = len(relative_coefficients)
        # Row magnitudes cancel when a direction is scaled to the amplitude.
        fixed_draws = relative_coefficients / np.max(
            np.abs(relative_coefficients), axis=1, keepdims=True
        )
    spectrum = _LocalModes(
        model,
        n_modes,
        sparse,
        eigen_tolerance,
        max_iterations,
        mode_indices=mode_indices,
    )
    if refine is not None and refine != "molsysmt" and not callable(refine):
        invalid("refine", "None, molsysmt or a callable")
    amplitude_nm = _positive_length(amplitude, "amplitude")
    radius = _positive_length(cluster_radius, "cluster_radius")
    rng = np.random.default_rng(seed)
    output, output_indices, output_nodes = _conformer_target(
        model, working, output_selection
    )
    target, target_indices, node_positions = output, output_indices, output_nodes
    output_positions = slice(None)
    anchor_atoms = model.atom_indices
    source_positions = anchor_positions = node_positions
    relaxation = {}
    modal_masses = []
    mass_parent_indices = []
    if reduced:
        environment = model.environment_atom_indices
        anchor_atoms = np.concatenate((model.atom_indices, environment))
        proposal_atoms = np.union1d(output_indices, anchor_atoms)
        if len(proposal_atoms) > len(output_indices):
            target, target_indices, node_positions = _conformer_target(
                model, working, proposal_atoms
            )
            output_positions = np.searchsorted(target_indices, output_indices)
        order = np.argsort(target_indices)
        anchor_positions = order[
            np.searchsorted(target_indices, anchor_atoms, sorter=order)
        ]
        source_positions = order[
            np.searchsorted(target_indices, model._source_atom_indices, sorter=order)
        ]
        relaxation = {
            "source_node_atom_indices": model._source_atom_indices.tolist(),
            "environment_atom_indices": environment.tolist(),
            "recovered_environment_atom_indices": environment[
                np.isin(environment, output_indices)
            ].tolist(),
            "source_masses": deepcopy(model._source_masses),
        }
    target_blocks, projection = (), None
    if rigid:
        target_blocks = output_blocks(
            model.molecular_system,
            model.atom_indices,
            target_indices,
            model._block_axes,
        )
    else:
        chemical_state = (
            _source_chemical_state(target)
            if interpolation_scope == "component"
            else None
        )
        projection = prepare_projection(
            model.molecular_system,
            anchor_atoms,
            target_indices,
            interpolation_scope,
            chemical_state="reference" if chemical_state is None else chemical_state,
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
    proposals_per_generation = []
    for generation in range(1, generations + 1):
        batch = []
        for parent in parent_ids:
            parent_structure = structures[parent]
            coordinates = parent_structure[node_positions]
            local, (modes, values) = spectrum.at_coordinates(
                reassembly, parent_structure[source_positions]
            )
            if (rigid or reduced) and not len(values):
                invalid("model", "one or more positive local modes on every parent")
            if reduced and local.mass_matrix is not None:
                # The raw eigenvectors have unit modal mass. Convert to Cartesian RMS units.
                rms_squared = np.einsum("ij,ij->j", modes, modes) / model.n_nodes
                modal_masses.append((1.0 / rms_squared).tolist())
                mass_parent_indices.append(parent)
                if fixed_draws is not None:
                    modes = modes / np.sqrt(rms_squared)
            displacements = []
            scaled_coefficients = []
            if fixed_draws is None:
                draws = (
                    rng.normal(size=len(values)) / np.sqrt(values)
                    for _ in range(samples_per_parent)
                )
            else:
                peaks = np.argmax(np.abs(modes), axis=0)
                modes = modes * np.sign(modes[peaks, np.arange(len(values))])
                draws = fixed_draws
            for coefficients in draws:
                shift = (modes @ coefficients).reshape(coordinates.shape)
                size = _rms(shift)
                if size == 0:
                    continue
                scale = amplitude_nm / size
                if rigid:
                    scaled_coefficients.append(coefficients * scale)
                else:
                    displacements.append(shift * scale)
            if scaled_coefficients:
                candidates = rigid_coordinates(
                    parent_structure,
                    coordinates,
                    modes.T.reshape(len(values), len(coordinates), 3),
                    np.stack(scaled_coefficients),
                    model._block_axes,
                    target_blocks,
                )
            elif displacements:
                fields = np.stack(displacements, axis=1)
                if reduced:
                    lifted = local._lift_environment(fields.transpose(1, 0, 2))
                    fields = np.concatenate((fields, lifted.transpose(1, 0, 2)), axis=0)
                projected, resolved_engine = projection.apply(
                    parent_structure[anchor_positions],
                    fields.reshape(len(anchor_atoms), -1),
                    parent_structure,
                    interpolation_engine,
                )
                candidates = parent_structure + projected.reshape(
                    len(parent_structure), len(displacements), 3
                ).transpose(1, 0, 2)
            else:
                continue
            for candidate in candidates:
                if refine is not None:
                    candidate = _refine_frame(
                        target, candidate, refine, refinement_platform
                    )
                batch.append((parent, candidate))
        proposals_per_generation.append(len(batch))
        representatives = (
            _average_linkage_representatives(batch, node_positions, radius, max_parents)
            if clustering == "average"
            else _leader_representatives(
                batch, rng.permutation(len(batch)), node_positions, radius, max_parents
            )
        )
        parent_ids = []
        for index in representatives:
            parent, candidate = batch[index]
            parent_ids.append(len(structures))
            structures.append(candidate)
            lineage.append(parent)
            generation_ids.append(generation)
        if not parent_ids:
            break
    if modal_masses:
        relaxation["modal_masses"] = {
            "structure_indices": mass_parent_indices,
            "value": modal_masses,
            "unit": relaxation["source_masses"]["unit"],
        }
    cutoff = model._network.cutoff
    cutoff = (
        {"kind": "all_pairs"}
        if isinstance(cutoff, str)
        else {
            "value": float(puw.get_value(cutoff, to_unit="nm")),
            "unit": "nm",
        }
    )
    return SampledConformations(
        _trajectory(output, [structure[output_positions] for structure in structures]),
        np.asarray(generation_ids),
        np.asarray(lineage),
        seed,
        output_indices.copy(),
        {
            **provenance,
            **spectrum.parameters(),
            "source_atom_count": int(msm.get(model.molecular_system, n_atoms=True)),
            "source_structure_index": int(model._input_structure_index),
            "source_chemical_state_index": _source_chemical_state(output),
            "cutoff": cutoff,
            "random_bit_generator": type(rng.bit_generator).__name__,
            "generations": generations,
            "samples_per_parent": samples_per_parent,
            "max_parents": max_parents,
            "proposals_per_generation": proposals_per_generation,
            "clustering": clustering,
            **(
                {"relative_coefficients": relative_coefficients.tolist()}
                if relative_coefficients is not None
                else {}
            ),
            "amplitude": {"value": amplitude_nm, "unit": "nm"},
            "cluster_radius": {"value": radius, "unit": "nm"},
            "node_indices_on_output": output_nodes.tolist(),
            **({"relaxation": relaxation} if reduced else {}),
            "interpolation_engine": resolved_engine,
            "interpolation_scope": None if rigid else interpolation_scope,
            **(
                {
                    "reconstruction": "rigid_blocks",
                    "rigid_blocks": [axis.tolist() for axis in model._block_axes],
                    "rigid_block_indices_on_output": [
                        axis.tolist() for axis in target_blocks
                    ],
                    "amplitude_metric": "tangent_cartesian_nodal_rms",
                }
                if rigid
                else {}
            ),
            "refinement": getattr(refine, "__qualname__", type(refine).__name__)
            if callable(refine)
            else refine,
            "refinement_platform": refinement_platform
            if refine == "molsysmt"
            else None,
        },
        model._credit(
            "sample_conformations",
            "clustenm",
            *(["clustrtb_reference"] if rigid or clustering == "average" else []),
            *sorted(spectrum.methods),
            *interpolation_references(resolved_engine),
        ),
    )
