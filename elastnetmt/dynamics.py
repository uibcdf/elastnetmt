"""Mode comparison and conformational exploration on explicit atom axes."""

from copy import deepcopy
from dataclasses import dataclass, field
from itertools import groupby

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from pyunitwizard.record import QuantityRecord
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import (
    _chemical_states,
    _coordinates_nm,
    atom_axis,
    check_crystal_mapping,
    check_rigid_block_axes,
    numeric_digest,
    read_numeric_archive,
    read_snapshot_archive,
    write_snapshot_archive,
)
from ._private.arguments import invalid, length, mechanical_quantity
from ._private.interpolation import interpolation_references, prepare_projection
from ._private.low_modes import (
    SPARSE_SOLVER_NAMES,
    sparse_eigenpairs,
    sparse_solver_citations,
    validate_sparse_window,
)
from ._private.mechanics import (
    check_minimization_report,
    check_minimization_stop,
    integration_endpoint,
    integration_route,
    mechanical_fingerprint,
    minimization_report_record,
)
from ._private.network_analysis import (
    NetworkAnalysis,
    ReducedNetwork,
    coordinates_axis,
    write_result_archive,
)
from ._private.rigid_sampling import output_blocks, rigid_coordinates
from ._private.smonitor import DegenerateNetworkError, MinimizationConvergenceError
from ._private.spectral import positive_mode_window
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
_PROPOSAL_SCHEMA = "elastnetmt.sampled_conformations@2"
_ENSEMBLE_AXES = ("atom_indices", "generations", "parents")
_ENSEMBLE_FIELDS = {
    _ENSEMBLE_SCHEMA: _ENSEMBLE_AXES,
    _PROPOSAL_SCHEMA: (*_ENSEMBLE_AXES, "proposal_coordinates_nm"),
}
_PATH_SCHEMA = "elastnetmt.conformational_path@1"
_BIDIRECTIONAL_PATH_SCHEMA = "elastnetmt.conformational_path@2"
_PATH_AXES = ("source_atoms", "target_atoms")
_PATH_QUANTITIES = ("rmsd_to_target", "aligned_target_coordinates")
_BRANCH_FAILURES = ("no_projected_progress", "underconstrained_network")
_BIDIRECTIONAL_STRATEGIES = ("alternating", "both_ways")
_MODE_COMPARISON_SCHEMA = "elastnetmt.mode_comparison@1"
_MODE_COMPARISON_ARRAYS = (
    "overlaps",
    "principal_cosines",
    "first_atoms",
    "second_atoms",
)


@dataclass(frozen=True)
class ModeComparison:
    """Mode overlaps and basis-invariant similarity in a common Cartesian coordinate system."""

    overlaps: np.ndarray
    principal_cosines: np.ndarray
    rmsip: float
    first_atoms: np.ndarray
    second_atoms: np.ndarray
    attribution: dict
    parameters: dict = field(default_factory=dict)

    def save(self, path):
        """Write the signed overlaps, atom correspondence and input provenance."""
        write_result_archive(
            path,
            {
                "schema": _MODE_COMPARISON_SCHEMA,
                "unit": "dimensionless",
                "rmsip": self.rmsip,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _MODE_COMPARISON_ARRAYS},
        )

    @classmethod
    def load(cls, path):
        """Read a comparison without rebuilding or solving the input models."""
        arrays, metadata = read_numeric_archive(
            path, _MODE_COMPARISON_SCHEMA, _MODE_COMPARISON_ARRAYS
        )
        overlaps, cosines = arrays["overlaps"], arrays["principal_cosines"]
        first = atom_axis(arrays["first_atoms"], np.iinfo(np.int64).max)
        second = atom_axis(arrays["second_atoms"], np.iinfo(np.int64).max)
        rmsip = metadata.get("rmsip")
        if (
            metadata.get("unit") != "dimensionless"
            or not isinstance(metadata.get("parameters"), dict)
            or not isinstance(metadata.get("attribution"), dict)
            or len(first) != len(second)
            or overlaps.ndim != 2
            or not overlaps.size
            or overlaps.dtype.kind != "f"
            or np.isinf(overlaps).any()
            or np.any(np.abs(overlaps) > 1 + 1e-12)
            or cosines.ndim != 1
            or cosines.dtype.kind != "f"
            or not 0 < len(cosines) <= min(overlaps.shape)
            or not np.all((0 <= cosines) & (cosines <= 1))
            or type(rmsip) not in (int, float)
            or not np.isclose(rmsip, np.sqrt(np.mean(cosines**2)), rtol=1e-12, atol=0)
        ):
            invalid("path", "dimensionless mode overlaps on the recorded axes")
        return cls(
            **arrays,
            rmsip=float(rmsip),
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )


def _mode_columns(model, n_modes, *, individual=False):
    model._solve()
    values = model._eigenvalues
    axis, _ = positive_mode_window(values, n_modes, allow_split=individual, cap=True)
    return model._eigenvectors[:, axis], model._eigenvalues[axis]


def _orthonormal_subspace(vectors):
    basis, values, _ = np.linalg.svd(vectors, full_matrices=False)
    tolerance = np.finfo(float).eps * max(vectors.shape) * values[0]
    return basis[:, values > tolerance]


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
    first, _ = _mode_columns(model, n_modes)
    second, _ = _mode_columns(other, n_modes)
    u = first[coordinates_axis(left, components)]
    v = second[coordinates_axis(right, components)]
    if u.shape[1] == 0 or v.shape[1] == 0:
        invalid("n_modes", "nonempty positive subspaces")
    unorm = np.linalg.norm(u, axis=0)
    vnorm = np.linalg.norm(v, axis=0)
    dot = u.T @ v
    scale = unorm[:, None] * vnorm
    overlaps = np.divide(dot, scale, out=np.full(dot.shape, np.nan), where=scale > 0)
    bases = [_orthonormal_subspace(vectors) for vectors in (u, v)]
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
        {
            "reference": {
                "model": model._model_metadata(),
                "n_modes": u.shape[1],
                "total_modes": getattr(
                    model,
                    "n_available_modes",
                    int(np.count_nonzero(model._eigenvalues > 0)),
                ),
            },
            "member": {
                "model": other._model_metadata(),
                "n_modes": v.shape[1],
                "total_modes": getattr(
                    other,
                    "n_available_modes",
                    int(np.count_nonzero(other._eigenvalues > 0)),
                ),
            },
        },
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
    target_atoms in the supplied endpoint. The aligned target coordinates use
    that same atom order. Parameters retain the input structure indices and
    spring law used for the reconstructions.

    Bidirectional paths contain the source branch followed by the reversed
    target branch. ``join_structure_index`` is the first structure of the
    reversed branch. ``rmsd_between_branches`` records the gap after each
    accepted step in calculation order, starting with the initial gap.
    For an unfinished path the join marks the discontinuity between branches.
    """

    molecular_system: object
    rmsd_to_target: object
    converged: bool
    reason: str
    source_atoms: np.ndarray
    target_atoms: np.ndarray
    parameters: dict
    attribution: dict
    aligned_target_coordinates: object | None = None
    rmsd_between_branches: object | None = None

    @property
    def structure_indices(self):
        """Zero-based positions of the structures on the path."""
        return np.arange(len(self.rmsd_to_target))

    @property
    def join_structure_index(self):
        """First target-branch structure index, or None for a one-way path."""
        return self.parameters.get("join_structure_index")

    @property
    def join_rmsd(self):
        """Cartesian gap between the branch tips, or None for a one-way path."""
        if self.rmsd_between_branches is None:
            return None
        return self.rmsd_between_branches[-1]

    def save(self, path):
        """Write a new NPZ archive with the path, aligned target and provenance."""
        _check_path_archive(self)
        names = _PATH_QUANTITIES
        schema = _PATH_SCHEMA
        if self.rmsd_between_branches is not None:
            names += ("rmsd_between_branches",)
            schema = _BIDIRECTIONAL_PATH_SCHEMA
        quantities = {
            name: QuantityRecord.from_quantity(
                getattr(self, name), field=f"conformational_path.{name}", unit="nm"
            ).to_dict()
            for name in names
        }
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": schema,
                "parameters": self.parameters,
                "attribution": self.attribution,
                "converged": self.converged,
                "reason": self.reason,
                **quantities,
            },
            **{name: getattr(self, name) for name in _PATH_AXES},
        )

    @classmethod
    def load(cls, path):
        """Restore and verify a saved adaptive path independently of its model."""
        system, axes, metadata = read_snapshot_archive(
            path, (_PATH_SCHEMA, _BIDIRECTIONAL_PATH_SCHEMA), _PATH_AXES
        )
        names = _PATH_QUANTITIES
        if metadata["schema"] == _BIDIRECTIONAL_PATH_SCHEMA:
            names += ("rmsd_between_branches",)
        quantities = {
            name: QuantityRecord.from_dict(metadata.get(name)).to_quantity(
                field=f"conformational_path.{name}",
                unit="nm",
                dimensionality={"[L]": 1},
            )
            for name in names
        }
        result = cls(
            system,
            **axes,
            **quantities,
            converged=metadata.get("converged"),
            reason=metadata.get("reason"),
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )
        _check_path_archive(result)
        return result


def _path_length(parameters, name):
    record = parameters.get(name)
    value = record.get("value") if isinstance(record, dict) else None
    if (
        type(value) not in (float, int)
        or not 0 < value < float("inf")
        or record.get("unit") != "nm"
    ):
        invalid("path", f"a positive {name} explicitly recorded in nm")
    return value


def _check_path_archive(result):
    params = result.parameters
    if not isinstance(params, dict) or not isinstance(result.attribution, dict):
        invalid("path", "adaptive path parameters and detached attribution")
    for side in ("source", "target"):
        count = params.get(f"{side}_atom_count")
        index = params.get(f"{side}_structure_index")
        if type(count) is not int or count <= 0 or type(index) is not int or index < 0:
            invalid("path", f"the {side} atom count and structure index")
        atom_axis(getattr(result, f"{side}_atoms"), count)

    lengths = ("step_size", "tolerance")
    if params.get("cutoff") != {"kind": "all_pairs"}:
        lengths += ("cutoff",)
    step, tolerance, *_ = (_path_length(params, name) for name in lengths)
    if (
        params.get("source_frame") != params["source_structure_index"]
        or params.get("alignment") not in ("least_rmsd", "reference_cartesian")
        or type(params.get("max_steps")) is not int
        or params["max_steps"] < 1
        or result.aligned_target_coordinates is None
    ):
        invalid("path", "the recorded adaptive path bounds, alignment and target")

    rmsd, target = (
        np.asarray(puw.get_value(getattr(result, name), to_unit="nm"), dtype=float)
        for name in _PATH_QUANTITIES
    )
    coords = _coordinates_nm(result.molecular_system)
    count, atoms = rmsd.size, len(result.source_atoms)
    bidirectional = result.rmsd_between_branches is not None
    if (
        not 1 + bidirectional <= count <= params["max_steps"] + 1 + bidirectional
        or rmsd.shape != (count,)
        or len(result.target_atoms) != atoms
        or target.shape != (atoms, 3)
        or coords.shape != (count, atoms, 3)
        or not all(np.isfinite(array).all() for array in (coords, target, rmsd))
        or np.any(rmsd < 0)
    ):
        invalid("path", "finite coordinates and RMSD on the mapped axes")
    distances = np.linalg.norm(coords - target, axis=(1, 2)) / np.sqrt(atoms)
    steps = np.linalg.norm(np.diff(coords, axis=0), axis=(1, 2)) / np.sqrt(atoms)
    if not np.allclose(distances, rmsd, rtol=1e-10, atol=1e-12):
        invalid("path", "RMSD consistent with the coordinates")

    state = params.get("source_chemical_state_index")
    if (
        (state is not None and (type(state) is not int or state < 0))
        or "source_chemical_state_index" not in params
        or _chemical_states(result.molecular_system, count) != [state] * count
    ):
        invalid("path", "the recorded chemical state for every path structure")
    if bidirectional:
        reason = _check_adaptive_join(result, coords, target, steps, step, tolerance)
        reasons = (reason,)
    else:
        if (
            params.get("strategy", "one_way") != "one_way"
            or "join_structure_index" in params
            or "branch_attempts" in params
            or np.any(np.diff(rmsd) >= 0)
            or np.any(steps > step * (1 + 1e-10) + 1e-12)
        ):
            invalid("path", "decreasing RMSD and bounded steps along a one-way path")
        reasons = _one_way_reasons(rmsd, tolerance, params["max_steps"])
    if (
        type(result.converged) is not bool
        or result.converged != ("converged" in reasons)
        or result.reason not in reasons
    ):
        invalid("path", "a termination status consistent with the path and tolerance")
    return coords


def _one_way_reasons(rmsd, tolerance, max_steps):
    return (
        ("converged",)
        if rmsd[-1] <= tolerance
        else (("maximum_steps",) if len(rmsd) == max_steps + 1 else _BRANCH_FAILURES)
    )


@dataclass(frozen=True)
class SampledConformations:
    """Sampled MolSysMT structures with generations, parent indices and RNG seed.

    atom_indices maps the output atoms to the source. Parameters record the
    source structure index and the positions of the modeled nodes on the output axis.
    When requested, proposal_coordinates_nm has the same structure and atom
    axes as the output. Row zero is the reference. Every other row contains
    the original proposal of that representative before refinement or dynamics.
    """

    molecular_system: object
    generations: np.ndarray
    parents: np.ndarray
    seed: int
    atom_indices: np.ndarray
    parameters: dict
    attribution: dict
    proposal_coordinates_nm: np.ndarray | None = None

    @property
    def structure_indices(self):
        """Positions of the sampled structures in the result system."""
        return np.arange(len(self.parents))

    @property
    def node_atom_indices(self):
        """Modeled atoms on the source axis, in model order."""
        return self.atom_indices[self.parameters["node_indices_on_output"]]

    def get_proposal_system(self):
        """Copy the output topology at the retained pre-refinement coordinates.

        The returned MolSysMT system uses the same output atom order and
        structure indices as ``molecular_system``. Row zero is the reference.
        Each proposal starts from its corresponding saved final parent.
        Enable ``retain_proposal_coordinates`` when sampling to use this method.
        """
        if self.proposal_coordinates_nm is None:
            invalid("samples", "an ensemble with original proposal coordinates")
        _check_ensemble_archive(self)
        return self._proposal_system()

    def _proposal_system(self):
        system = msm.copy(self.molecular_system)
        msm.set(
            system, coordinates=puw.quantity(self.proposal_coordinates_nm.copy(), "nm")
        )
        return system

    @property
    def proposal_history(self):
        """Return a detached record of each evaluated proposal in draw order.

        Cluster indices restart at zero per generation. A leader search
        can stop at its cap before visiting all proposals. Those remaining
        have cluster index None. Only retained proposals have a structure
        index. Node RMS distances from the parent are in nm, before and after
        optional refinement and before representative dynamics. Dynamics
        have separate convergence records keyed by structure index.
        For explicit mixtures since history version 2, ``mode_signs``
        maps each parent's local eigensolver directions to the sampling
        convention. ``mode_rms`` gives the RMS of each column used in the
        draw, after any mass conversion. ``parent_mode_coefficients`` are
        dimensionless weights on the original signed unit-RMS directions,
        in ``mode_indices`` order. Multiply by the requested amplitude to
        reconstruct the linear node displacement. This is the tangent
        before finite block rotations, interpolation or refinement.
        Older archives return their original density records or None.
        """
        table = self.parameters.get("density_selection", self.parameters)
        return deepcopy(table.get("proposals"))

    @property
    def minimization_summary(self):
        """Count representative outcomes, excluding the initial structure.

        Geometric ensembles have no summary. The budget count is unavailable
        in older archives with physical force measurements alone.
        """
        dynamics = self.parameters.get("dynamics")
        if dynamics is None:
            return None
        return _minimization_counts(dynamics["records"])

    @property
    def minimization_by_generation(self):
        """Summarize the representatives retained in each generation, in order.

        Each row adds a generation number and ``early_returns`` to the summary
        counts. Only measured failures before the iteration limit count as
        early returns. A budget stop can coincide with confirmed convergence.
        Both stop counts are None for older force-only records. Geometric
        ensembles return None.
        """
        dynamics = self.parameters.get("dynamics")
        if dynamics is None:
            return None

        def generation(row):
            return int(self.generations[row["structure_index"]])

        return [
            _minimization_counts(rows, generation=number)
            for number, rows in groupby(dynamics["records"], generation)
        ]

    def save(self, path):
        """Write a new NPZ archive with structures, lineage and attribution."""
        _check_ensemble_archive(self)
        schema = (
            _ENSEMBLE_SCHEMA
            if self.proposal_coordinates_nm is None
            else _PROPOSAL_SCHEMA
        )
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": schema,
                "seed": self.seed,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _ENSEMBLE_FIELDS[schema]},
        )

    @classmethod
    def load(cls, path):
        """Reopen a mapped ensemble and its recorded lineage from an archive."""
        system, axes, metadata = read_snapshot_archive(path, _ENSEMBLE_FIELDS)
        result = cls(
            system,
            **axes,
            seed=metadata.get("seed"),
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )
        _check_ensemble_archive(result)
        return result


def _minimization_counts(records, *, generation=None):
    """Keep the measured outcome independent of the optimizer stop reason."""
    counts = dict(representatives=0, converged=0, unconverged=0, unmeasured=0)
    has_stops = True
    exhausted = early = 0
    for row in records:
        counts["representatives"] += 1
        report = row.get("minimization_report")
        status = report["converged"] if report else row["minimization_converged"]
        if status is None:
            counts["unmeasured"] += 1
        else:
            counts["converged" if status else "unconverged"] += 1
        stop = report or row.get("minimization_stop")
        if stop is None:
            has_stops = False
        else:
            exhausted += stop["stop_reason"] == "iteration_budget"
            early += status is False and stop["stop_reason"] == "engine_returned"
    counts["budget_exhausted"] = exhausted if has_stops else None
    if generation is not None:
        counts.update(generation=generation, early_returns=early if has_stops else None)
    return counts


def _proposal_digest(coordinates, atoms, parents, records):
    retained = sorted(
        (row["structure_index"], row["proposal_index"], row["draw_index"])
        for row in records
        if row["status"] == "retained"
    )
    return numeric_digest(
        retained, dict(coordinates_nm=coordinates, atom_indices=atoms, parents=parents)
    )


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

    if "representative" in params and (
        params.get("clustering") != "average"
        or params["representative"] not in ("medoid", "prody")
    ):
        invalid("path", "an average-linkage representative rule")

    check_crystal_mapping(params, atoms[nodes])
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
    if "dynamics" in params:
        _check_representative_dynamics(params["dynamics"], count, result.seed)
    raw = result.proposal_coordinates_nm
    if raw is not None and (
        not isinstance(raw, np.ndarray)
        or raw.dtype.kind != "f"
        or raw.shape != xyz.shape
        or not np.isfinite(raw).all()
        or not _same_ensemble_coordinates(raw[0], xyz[0])
        or "proposal_history_version" not in params
    ):
        invalid("path", "original proposal coordinates on the same reference and axes")
    if "proposal_history_version" in params or "proposals" in params:
        _check_proposals(params, parents, generations, xyz, nodes, raw)
    if (raw is None and "proposal_coordinates_digest" in params) or (
        raw is not None
        and params.get("proposal_coordinates_digest")
        != _proposal_digest(raw, atoms, parents, result.proposal_history)
    ):
        invalid("path", "unchanged original proposals and retained draw identities")


def _same_ensemble_coordinates(first, second):
    """Allow only float64 roundoff when MolSysMT converts the saved lengths."""
    return np.allclose(first, second, rtol=8 * np.finfo(float).eps, atol=0)


def _check_proposals(params, parents, generations, xyz, nodes, original_coordinates):
    """Check the draw, density filter and retained structure axes together."""

    def require(condition):
        if not condition:
            invalid("path", "a complete proposal history matching the sampled lineage")

    def number(value):
        return type(value) in (int, float) and -float("inf") < value < float("inf")

    version = params.get("proposal_history_version")
    density = params.get("density_selection")
    require(type(version) is int and version in (1, 2))
    require(density is None or isinstance(density, dict) and "proposals" not in params)
    rows = (params if density is None else density).get("proposals")
    target = params.get("samples_per_parent")
    extra = 0 if density is None else density.get("replacement_budget_per_parent")
    require(isinstance(rows, list) and type(target) is int and target > 0)
    require(type(extra) is int and extra >= 0)
    if density is not None:
        threshold = density.get("minimum_score")
        require(number(threshold) and -1 <= threshold <= 1)
    ranks = params.get("mode_indices")
    width = params.get("n_modes")
    require(ranks is None or isinstance(ranks, list) and len(ranks) > 0)
    if version == 2:
        fixed = params.get("relative_coefficients")
        amplitude = params.get("amplitude")
        require(ranks is not None and all(type(i) is int and i >= 0 for i in ranks))
        require(len(set(ranks)) == len(ranks) and not extra)
        require(isinstance(fixed, list) and len(fixed) == target)
        require(isinstance(amplitude, dict) and amplitude.get("unit") == "nm")
        require(number(amplitude.get("value")) and amplitude["value"] > 0)
    require(width == "all" or type(width) is int and width > 0)
    counts = params.get("proposals_per_generation")
    limit = params.get("max_parents")
    require(type(limit) is int and limit > 0)
    require(params.get("clustering") in ("average", "leader"))
    depth = min(params["generations"], int(generations[-1]) + 1)
    require(isinstance(counts, list) and len(counts) == depth)
    require(all(type(n) is int and n >= 0 for n in counts))
    admitted = [0] * depth
    retained = set()
    first_child = np.searchsorted(generations, np.arange(1, depth + 2))
    index = 0
    for parent in np.flatnonzero(generations < depth):
        generation = int(generations[parent]) + 1
        passed = 0
        parent_width = None if ranks is None else len(ranks)
        for draw in range(target + extra):
            require(index < len(rows) and isinstance(rows[index], dict))
            row = rows[index]
            for key, value in (
                ("proposal_index", index),
                ("draw_index", draw),
                ("generation", generation),
                ("parent_structure_index", parent),
            ):
                require(type(row.get(key)) is int and row[key] == value)
            index += 1
            coefficients = row.get("scaled_modal_coefficients")
            require(isinstance(coefficients, list) and len(coefficients) > 0)
            require(all(map(number, coefficients)) and any(coefficients))
            if parent_width is None:
                parent_width = len(coefficients)
                require(width == "all" or parent_width <= width)
            require(len(coefficients) == parent_width)
            if version == 2:
                signs = row.get("mode_signs")
                sizes = row.get("mode_rms")
                weights = row.get("parent_mode_coefficients")
                for vector in (signs, sizes, weights, fixed[draw]):
                    require(isinstance(vector, list) and len(vector) == parent_width)
                    require(all(map(number, vector)))
                require(all(type(s) is int and abs(s) == 1 for s in signs))
                require(all(s > 0 for s in sizes) and any(fixed[draw]))
                if not draw:
                    basis = signs, sizes
                require(basis == (signs, sizes))
                raw = np.asarray(fixed[draw])
                require(
                    np.allclose(
                        coefficients / np.max(np.abs(coefficients)),
                        raw / np.max(np.abs(raw)),
                        rtol=1e-12,
                        atol=0,
                    )
                )
                expected = np.asarray(coefficients) * signs * sizes / amplitude["value"]
                require(np.allclose(weights, expected, rtol=1e-12, atol=0))
            else:
                require(
                    not {
                        "mode_signs",
                        "mode_rms",
                        "parent_mode_coefficients",
                    }.intersection(row)
                )
            require(number(row.get("node_rms_nm")) and row["node_rms_nm"] >= 0)
            if params.get("refinement") is not None:
                rms = row.get("refined_node_rms_nm")
                require(number(rms) and rms >= 0)
            else:
                require("refined_node_rms_nm" not in row)
            status = row.get("status")
            if status != "retained":
                require("structure_index" not in row)
            if density is None or status != "retained" or "dynamics" not in params:
                require("post_dynamics_score" not in row)
            else:
                require("post_dynamics_score" in row)
                post = row["post_dynamics_score"]
                require(post is None or number(post))
            if density is not None:
                require("score" in row)
                score = row["score"]
                if score is None:
                    require(
                        status == "undefined_density" and "cluster_index" not in row
                    )
                    continue
                require(number(score))
                if score < threshold:
                    require(status == "below_threshold" and "cluster_index" not in row)
                    continue
            require(status in ("retained", "clustered_out"))
            require("cluster_index" in row)
            cluster = row["cluster_index"]
            start, end = first_child[generation - 1 : generation + 1]
            require(0 < end - start <= limit)
            if cluster is None:
                require(params["clustering"] == "leader" and end - start == limit)
            else:
                require(type(cluster) is int and 0 <= cluster < counts[generation - 1])
                if cluster >= end - start:
                    require(params["clustering"] == "average" and end - start == limit)
            if status == "retained":
                child = row.get("structure_index")
                require(type(child) is int and 0 < child < len(parents))
                require(cluster == child - start)
                require(child not in retained and parents[child] == parent)
                if original_coordinates is not None:
                    distance = _rms(
                        original_coordinates[child, nodes] - xyz[parent, nodes]
                    )
                    require(
                        np.isclose(distance, row["node_rms_nm"], rtol=1e-10, atol=1e-12)
                    )
                    if "dynamics" not in params and params.get("refinement") is None:
                        require(
                            _same_ensemble_coordinates(
                                original_coordinates[child], xyz[child]
                            )
                        )
                if "dynamics" not in params:
                    saved_rms = _rms(xyz[child, nodes] - xyz[parent, nodes])
                    measured = row.get("refined_node_rms_nm", row["node_rms_nm"])
                    require(np.isclose(saved_rms, measured, rtol=1e-10, atol=1e-12))
                retained.add(child)
            admitted[generation - 1] += 1
            passed += 1
            if passed == target:
                break
    require(index == len(rows) and admitted == counts)
    require(len(retained) == len(parents) - 1)


def _dynamics_measure(record, name, unit):
    quantity = record.get(name)
    value = quantity.get("value") if isinstance(quantity, dict) else None
    if (
        type(value) not in (int, float)
        or not -float("inf") < value < float("inf")
        or quantity.get("unit") != unit
    ):
        invalid("path", f"finite short dynamics {name} in {unit}")
    return value


def _check_representative_dynamics(settings, count, seed):
    records = settings.get("records") if isinstance(settings, dict) else None
    if not isinstance(records, list) or len(records) != count - 1:
        invalid("path", "one short dynamics record per sampled representative")
    require_convergence = settings.get("require_convergence", False)
    if type(require_convergence) is not bool:
        invalid("path", "a boolean require_convergence setting")
    if any(
        type(settings.get(key)) is not int or settings[key] < 1
        for key in ("steps", "minimization_iterations")
    ):
        invalid("path", "positive short dynamics and minimization budgets")
    if any(
        _dynamics_measure(settings, name, unit) <= 0
        for name, unit in (
            ("temperature", "kelvin"),
            ("friction", "1/ps"),
            ("time_step", "ps"),
            ("force_tolerance", "kJ/mol/nm"),
        )
    ):
        invalid("path", "positive short dynamics settings with their recorded units")
    tolerance = settings["force_tolerance"]["value"]
    constraint_count = settings.get("constraint_count", 0)
    if type(constraint_count) is not int or constraint_count < 0:
        invalid("path", "a nonnegative short dynamics constraint count")
    digest = settings.get("openmm_system_sha256")
    if digest is not None and (
        not isinstance(digest, str)
        or len(digest) != 64
        or any(character not in "0123456789abcdef" for character in digest)
        or any(
            settings.get(name) is not None
            for name in ("forcefield", "implicit_solvent", "constraints")
        )
    ):
        invalid("path", "a fingerprint for the supplied short dynamics model")
    # Legacy unconstrained archives contain the physical force alone.
    compact_stop = not constraint_count and "require_convergence" in settings
    for index, row in enumerate(records, start=1):
        if not isinstance(row, dict) or any(
            type(row.get(name)) is not int or row[name] != expected
            for name, expected in (
                ("structure_index", index),
                ("integrator_seed", seed + 2 * index - 1),
                ("velocity_seed", seed + 2 * index),
            )
        ):
            invalid("path", "short dynamics records in structure and seed order")
        _dynamics_measure(row, "potential_energy", "kJ/mol")
        if compact_stop:
            check_minimization_stop(
                row.get("minimization_stop"), settings["minimization_iterations"]
            )
        elif "minimization_stop" in row:
            invalid("path", "a single, consistent minimization stop record")
        if constraint_count:
            _check_constrained_representative(row, settings)
        else:
            force = _dynamics_measure(row, "minimization_force_rms", "kJ/mol/nm")
            if (
                "minimization_report" in row
                or force < 0
                or row.get("minimization_converged") is not (force <= tolerance)
            ):
                invalid(
                    "path",
                    "a minimization status consistent with the recorded force RMS",
                )
        if require_convergence and not row["minimization_converged"]:
            invalid("path", "confirmed minimization convergence before integration")


def _check_constrained_representative(record, settings):
    report = record.get("minimization_report")
    check_minimization_report(
        report,
        budget=settings["minimization_iterations"],
        tolerance=settings["force_tolerance"],
        constrained=True,
    )
    if (
        "minimization_force_rms" not in record
        or record["minimization_force_rms"] != report["force_rms"]
        or record.get("minimization_converged") is not (report["converged"] is True)
    ):
        invalid(
            "path", "a constrained minimization report for the sampled representative"
        )
    if report["force_rms"] is not None:
        _dynamics_measure(record, "minimization_force_rms", "kJ/mol/nm")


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
    environment_motion: str = "relaxed"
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
                self.reduction_axis,
                masses=self.masses,
                retain_environment=True,
                environment_motion=self.environment_motion,
            )
        return self.rebuilt


def _prepare_reassembly(model, *, sampling=False):
    model_type = type(model)
    blocks, reduction_axis, masses = None, None, None
    environment_motion = "relaxed"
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
            environment_motion = model._environment_motion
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
    if callable(model._network.spring):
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
    spring = model._network.spring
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
        _AnmReassembly(
            system,
            model_type,
            options,
            blocks,
            reduction_axis,
            masses,
            environment_motion,
        ),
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
            modes, values = _mode_columns(
                rebuilt, self.n_modes, individual=self.mode_indices is not None
            )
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
    msm.append_structures(
        result, puw.quantity(np.asarray(coordinates), "nm"), in_place=True
    )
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


def _cutoff_record(cutoff):
    if isinstance(cutoff, str):
        return {"kind": "all_pairs"}
    return {"value": float(puw.get_value(cutoff, to_unit="nm")), "unit": "nm"}


def _advance_adaptive(current, target, distance, reassembly, spectrum, step):
    try:
        _, (modes, _) = spectrum.at_coordinates(reassembly, current)
    except DegenerateNetworkError:
        return None, distance, "underconstrained_network"
    displacement = (target - current).ravel()
    shift = (modes @ (modes.T @ displacement)).reshape(current.shape)
    size = _rms(shift)
    if size <= np.finfo(float).eps * max(1, distance):
        return None, distance, "no_projected_progress"
    candidate = current + shift * min(1, step / size)
    remaining = _rms(target - candidate)
    if not remaining < distance:
        return None, distance, "no_projected_progress"
    return candidate, remaining, "accepted"


def _next_adaptive_branch(strategy, attempts, budget):
    if not attempts:
        return 0
    side, outcome = attempts[-1]
    if strategy == "alternating":
        if (
            outcome != "accepted"
            and len(attempts) > 1
            and attempts[-2][1] != "accepted"
        ):
            return None
        return 1 - side
    if side == 0:
        return int(outcome != "accepted" or len(attempts) >= (budget + 1) // 2)
    if outcome == "accepted":
        return 1
    return None


def _bidirectional_adaptive(
    source, target, reassembly, spectrum, step, tolerance, budget, strategy
):
    branches = ([source], [target])
    gaps = [_rms(target - source)]
    attempts = []
    join_limit = min(step, tolerance)
    reason = "maximum_steps"
    for _ in range(budget):
        if gaps[-1] <= join_limit:
            break
        side = _next_adaptive_branch(strategy, attempts, budget)
        if side is None:
            reason = attempts[-1][1]
            break
        candidate, distance, outcome = _advance_adaptive(
            branches[side][-1],
            branches[1 - side][-1],
            gaps[-1],
            reassembly,
            spectrum,
            step,
        )
        attempts.append([side, outcome])
        if candidate is not None:
            branches[side].append(candidate)
            gaps.append(distance)
    source_branch, target_branch = branches
    metadata = {
        "strategy": strategy,
        "join_structure_index": len(source_branch),
        "branch_attempts": attempts,
    }
    if gaps[-1] <= join_limit:
        reason = "converged"
    return source_branch + target_branch[::-1], gaps, reason, metadata


def _check_adaptive_join(result, coords, target, steps, step, tolerance):
    params = result.parameters
    strategy, join, attempts = (
        params.get(name)
        for name in ("strategy", "join_structure_index", "branch_attempts")
    )
    budget = params["max_steps"]
    gaps = np.asarray(puw.get_value(result.rmsd_between_branches, to_unit="nm"))
    if (
        strategy not in _BIDIRECTIONAL_STRATEGIES
        or type(join) is not int
        or not 1 <= join < len(coords)
        or not isinstance(attempts, list)
        or len(attempts) > budget
        or gaps.shape != (len(coords) - 1,)
        or not np.isfinite(gaps).all()
        or np.any(gaps < 0)
        or not np.allclose(coords[-1], target, rtol=1e-10, atol=1e-12)
        or np.any(steps[: join - 1] > step * (1 + 1e-10) + 1e-12)
        or np.any(steps[join:] > step * (1 + 1e-10) + 1e-12)
    ):
        invalid("path", "bounded branch steps and a mapped bidirectional join")

    positions = [0, len(coords) - 1]
    tips = [join - 1, join]
    join_limit = min(step, tolerance)
    measured = [_rms(coords[positions[1]] - coords[positions[0]])]
    checked_attempts = []
    for attempt in attempts:
        side = _next_adaptive_branch(strategy, checked_attempts, budget)
        if (
            not isinstance(attempt, list)
            or len(attempt) != 2
            or side is None
            or type(attempt[0]) is not int
            or attempt[0] != side
            or attempt[1] not in ("accepted", *_BRANCH_FAILURES)
            or measured[-1] <= join_limit
        ):
            invalid("path", "the recorded order and outcomes of the branch attempts")
        checked_attempts.append(attempt)
        if attempt[1] == "accepted":
            if positions[side] == tips[side]:
                invalid("path", "one saved structure for each accepted branch step")
            positions[side] += 1 if side == 0 else -1
            gap = _rms(coords[positions[1]] - coords[positions[0]])
            if gap >= measured[-1]:
                invalid("path", "decreasing RMSD between the advancing branch tips")
            measured.append(gap)
    if (
        positions != tips
        or not np.allclose(gaps, measured, rtol=1e-10, atol=1e-12)
        or params.get("spectral_solves")
        != sum(outcome != "underconstrained_network" for _, outcome in attempts)
    ):
        invalid("path", "branch RMSD and solve counts consistent with the saved join")
    if measured[-1] <= join_limit:
        return "converged"
    if len(attempts) == budget:
        return "maximum_steps"
    if _next_adaptive_branch(strategy, attempts, budget) is not None:
        invalid("path", "an exhausted budget or stalled branches for an open join")
    return attempts[-1][1]


@signal(tags=["enm", "path"])
@arg_digest()
def adaptive_anm(
    model,
    target,
    *,
    target_selection=None,
    target_structure_index=0,
    strategy="one_way",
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

    Adaptive ANM rebuilds the network at each attempted step. The default
    ``one_way`` strategy advances toward the aligned target. ``alternating``
    moves the two branch tips toward each other in turn. ``both_ways`` gives
    the source branch up to half the attempt budget, rounded up, then moves
    the target branch toward it. Both branches use the source model and
    topology on the common mapped atom axis. ``max_steps`` is the total
    attempt budget. A join converges when its Cartesian RMSD is at most both
    ``tolerance`` and ``step_size``.

    MolSysMT aligns the mapped target to the reference for rotationally
    invariant models. For an oriented membrane slab, both inputs must use the
    same slab coordinate system and the target is used in those axes.
    ``target_structure_index`` selects one zero-based endpoint from the target
    system. The result contains every accepted structure on the modeled atom
    axis, the aligned target coordinates and a termination reason.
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
    target = msm.convert(
        target, to_form="molsysmt.MolSys", structure_indices=target_structure_index
    )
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
    branch_gaps, traversal = None, {}
    methods = ["adaptive"]
    if strategy == "one_way":
        structures = [current]
        separations = [_rms(endpoint - current)]
        reason = "maximum_steps"
        for _ in range(max_steps):
            if separations[-1] <= tolerance_nm:
                break
            candidate, distance, outcome = _advance_adaptive(
                structures[-1], endpoint, separations[-1], reassembly, spectrum, step_nm
            )
            if candidate is None:
                reason = outcome
                break
            structures.append(candidate)
            separations.append(distance)
        if separations[-1] <= tolerance_nm:
            reason = "converged"
    else:
        structures, gaps, reason, traversal = _bidirectional_adaptive(
            current,
            endpoint,
            reassembly,
            spectrum,
            step_nm,
            tolerance_nm,
            max_steps,
            strategy,
        )
        separations = [_rms(endpoint - coordinates) for coordinates in structures]
        branch_gaps = puw.quantity(gaps, "nm")
        methods.append("adaptive_reference")
    return ConformationalPath(
        _trajectory(working, structures),
        puw.quantity(separations, "nm"),
        reason == "converged",
        reason,
        model.atom_indices.copy(),
        np.asarray(selected),
        {
            **provenance,
            **spectrum.parameters(),
            **traversal,
            "source_atom_count": int(msm.get(model.molecular_system, n_atoms=True)),
            "source_structure_index": int(model._input_structure_index),
            "source_chemical_state_index": _source_chemical_state(working),
            "target_atom_count": int(msm.get(target, n_atoms=True)),
            "target_structure_index": target_structure_index,
            "cutoff": _cutoff_record(model._network.cutoff),
            "alignment": "reference_cartesian"
            if model._fixed_orientation
            else "least_rmsd",
            "max_steps": max_steps,
            "step_size": {"value": step_nm, "unit": "nm"},
            "tolerance": {"value": tolerance_nm, "unit": "nm"},
        },
        model._credit("adaptive_anm", *methods, *sorted(spectrum.methods)),
        aligned_target_coordinates=puw.quantity(endpoint, "nm"),
        rmsd_between_branches=branch_gaps,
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


@dep_digest("openmm")
def _prepare_representative_dynamics(
    template,
    steps,
    temperature,
    friction,
    time_step,
    force_tolerance,
    minimization_iterations,
    forcefield,
    implicit_solvent,
    platform,
    *,
    require_convergence,
    constraints,
    openmm_system,
):
    import openmm

    chemical_state = _source_chemical_state(template)
    mechanics_state = msm.get(template, reference_chemical_state_index=True)
    if chemical_state is not None and chemical_state != mechanics_state:
        invalid(
            "output_selection", "a prepared system in its mechanics reference state"
        )
    settings = {
        "to_form": "openmm.Context",
        "platform": platform,
        "temperature": puw.quantity(temperature, "kelvin"),
        "friction": puw.quantity(friction, "1/ps"),
        "time_step": puw.quantity(time_step, "ps"),
    }
    count = msm.get(template, n_atoms=True)
    model_digest = None
    if openmm_system is None:
        forcefield = "AMBER14" if forcefield is None else forcefield
        constraints = "none" if constraints is None else constraints
        context = msm.convert(
            template,
            forcefield=forcefield,
            implicit_solvent=implicit_solvent,
            non_bonded_method="no cutoff",
            constraints=constraints,
            **settings,
        )
    else:
        if (
            not isinstance(openmm_system, openmm.System)
            or openmm_system.getNumParticles() != count
            or openmm_system.usesPeriodicBoundaryConditions()
        ):
            invalid(
                "openmm_system", "one nonperiodic OpenMM particle per prepared atom"
            )
        if any(
            value is not None for value in (forcefield, implicit_solvent, constraints)
        ):
            invalid(
                "openmm_system",
                "a complete mechanical model supplied without forcefield or constraint settings",
            )
        model_digest = mechanical_fingerprint(openmm_system)
        context = msm.convert(
            msm.copy(openmm_system),
            coordinates=msm.get(template, coordinates=True),
            **settings,
        )
    mechanics = context.getSystem()
    if mechanics.getNumParticles() != count:
        invalid("output_selection", "one OpenMM particle per prepared atom")
    return context, {
        "steps": steps,
        "temperature": {"value": temperature, "unit": "kelvin"},
        "friction": {"value": friction, "unit": "1/ps"},
        "time_step": {"value": time_step, "unit": "ps"},
        "force_tolerance": {"value": force_tolerance, "unit": "kJ/mol/nm"},
        "minimization_iterations": minimization_iterations,
        "require_convergence": require_convergence,
        "forcefield": forcefield,
        "implicit_solvent": implicit_solvent,
        "constraints": constraints,
        "constraint_count": mechanics.getNumConstraints(),
        "openmm_system_sha256": model_digest,
        "platform": context.getPlatform().getName(),
        "integrator": type(context.getIntegrator()).__name__,
        "integration_route": integration_route(),
        "openmm_version": openmm.__version__,
        "records": [],
    }


def _evolve_representative(
    context, candidate, settings, structure_index, seed, *, generation, parent
):
    integrator = context.getIntegrator()
    velocity_seed = seed + 2 * structure_index
    integrator.setRandomNumberSeed(velocity_seed - 1)
    context.reinitialize(preserveState=False)
    msm.set(context, coordinates=puw.quantity(candidate[None], "nm"))
    tolerance = settings["force_tolerance"]["value"]
    minimized = msm.molecular_mechanics.potential_energy_minimization(
        context,
        in_place=True,
        return_report=True,
        force_tolerance=puw.quantity(tolerance, "kJ/mol/nm"),
        max_iterations=settings["minimization_iterations"],
    )["report"]
    report = minimization_report_record(minimized)
    converged = report["converged"] is True
    if settings["require_convergence"] and not converged:
        raise MinimizationConvergenceError(
            minimization_report=report,
            completed_records=settings["records"],
            extra={
                "generation": generation,
                "structure_index": structure_index,
                "parent_structure_index": int(parent),
                "outcome": "unmeasured"
                if report["converged"] is None
                else "unconverged",
                "iterations": report["iterations"],
                "max_iterations": report["max_iterations"],
                "stop_reason": report["stop_reason"],
            },
        )
    force = report["force_rms"]
    if force is not None and not np.isfinite(force["value"]):
        invalid("dynamics_steps", "a finite force measurement before short dynamics")
    xyz, _, energy, _ = integration_endpoint(
        context,
        settings["steps"],
        temperature=settings["temperature"]["value"],
        velocity_seed=velocity_seed,
    )
    if not np.isfinite(xyz).all() or not np.isfinite(energy):
        invalid(
            "dynamics_steps",
            "finite coordinates and energies after short dynamics",
        )
    settings["records"].append(
        {
            "structure_index": structure_index,
            "integrator_seed": velocity_seed - 1,
            "velocity_seed": velocity_seed,
            "minimization_force_rms": force,
            "minimization_converged": converged,
            **(
                {"minimization_report": report}
                if settings["constraint_count"]
                else {
                    "minimization_stop": {
                        "iterations": report["iterations"],
                        "stop_reason": report["stop_reason"],
                    }
                }
            ),
            "potential_energy": {"value": energy, "unit": "kJ/mol"},
        }
    )
    return xyz


def _cluster_representative(indices, distances, rule):
    if len(indices) <= 2:
        return indices[0]
    block = distances[np.ix_(indices, indices)]
    if rule == "medoid":
        return indices[np.argmin(block.sum(axis=1))]
    scale = np.std(squareform(block, checks=False))
    if scale == 0:
        return indices[0]
    similarity = np.exp(-block / scale)
    return indices[np.argmax(similarity.sum(axis=1))]


def _proposal_nodes(batch, node_positions):
    """Keep the common Cartesian axes and the model's ordered node selection."""
    from molsysmt.native import Structures

    xyz = np.stack([candidate[node_positions] for _, candidate in batch])
    return Structures(coordinates=puw.quantity(xyz, "nm"))


def _average_linkage_representatives(
    batch, node_positions, radius, maximum, rule="medoid", *, records=None
):
    """Choose one proposal per cluster in descending population order."""
    if len(batch) < 2:
        if batch and records is not None:
            records[0]["cluster_index"] = 0
        return range(len(batch))
    rmsd = msm.structure.get_pairwise_rmsd(
        _proposal_nodes(batch, node_positions), selection="all", method="positional"
    )["rmsd"]
    matrix = puw.get_value(rmsd, to_unit="nm")
    hierarchy = linkage(squareform(matrix), method="average")
    labels = fcluster(hierarchy, radius, criterion="distance")
    members = [np.flatnonzero(labels == label) for label in np.unique(labels)]
    members.sort(key=lambda indices: (-len(indices), indices[0]))
    if records is not None:
        for cluster, indices in enumerate(members):
            for i in indices:
                records[i]["cluster_index"] = cluster
    return [
        _cluster_representative(indices, matrix, rule) for indices in members[:maximum]
    ]


def _leader_representatives(batch, order, node_positions, radius, maximum, records):
    representatives = []
    nodes = None
    # Calculate distances once per leader. Only publish assignments as the
    # seeded traversal reaches them, including its early stop at the cap.
    labels = np.full(len(batch), -1, dtype=int)
    for index in order:
        if labels[index] >= 0:
            records[index]["cluster_index"] = int(labels[index])
            continue
        cluster = len(representatives)
        labels[index] = cluster
        records[index]["cluster_index"] = cluster
        representatives.append(index)
        if len(representatives) == maximum:
            break
        remaining = np.flatnonzero(labels < 0)
        if len(remaining):
            if nodes is None:
                nodes = _proposal_nodes(batch, node_positions)
            rmsd = msm.structure.get_rmsd(
                nodes,
                selection="all",
                structure_indices=remaining,
                reference_structure_index=int(index),
                use_gpu=False,
            )
            labels[remaining[puw.get_value(rmsd, to_unit="nm") <= radius]] = cluster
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
    representative=None,
    seed=0,
    refine=None,
    retain_proposal_coordinates=False,
    dynamics_steps=0,
    temperature="300 kelvin",
    friction="1/ps",
    time_step="1 femtosecond",
    force_tolerance="10 kJ/mol/nm",
    minimization_iterations=1000,
    require_convergence=False,
    forcefield=None,
    implicit_solvent=None,
    constraints=None,
    openmm_system=None,
    output_selection=None,
    refinement_platform="CPU",
    interpolation_engine="vectorized",
    interpolation_scope="global",
    sparse=False,
    eigen_tolerance=1e-8,
    max_iterations=100,
    density_map=None,
    minimum_density_score=-1.0,
    density_replacements=0,
    skip_digestion=False,
):
    """Sample and cluster weighted combinations of local ANM, RTB or VSA modes.

    Each generation samples every retained parent. In the common reference
    axes, select representatives by RMSD with ``clustering='leader'`` or
    ``'average'``. Average linkage keeps actual proposals and favors larger
    clusters if capped by ``max_parents``. Its default ``representative='medoid'``
    minimizes summed RMSD. ``representative='prody'`` maximizes summed
    exponential RMSD similarity with the cluster's pairwise RMSD standard
    deviation as the scale. Equal scores and zero-variance clusters use the
    first proposal. MolSysMT measures positional RMSD without fitting.
    Average linkage requires a quadratic matrix and follows the work and
    memory limits of ``get_pairwise_rmsd``. Leader selection uses one
    reference at a time. Random modal coefficients have variance
    inverse to eigenvalue before each draw is normalized to the requested
    RMS displacement. ``mode_indices`` selects up to three zero-based ranks
    on each parent's positive spectrum and supersedes ``n_modes``. The
    rank is evaluated independently at each parent. To enumerate fixed signed
    mixtures, supply ``relative_coefficients`` with one nonzero row per
    proposal and one column per explicit mode index. This replaces random
    draws and ``samples_per_parent``. For these mixtures, the largest absolute
    Cartesian component fixes each eigenvector's sign at each parent.
    Use the signed weights in ``proposal_history`` to compare with
    ``traverse_modes`` on that parent when the eigensolver bases agree.
    Rank alone cannot identify a vector across degenerate eigenspaces.
    Optional refinement takes
    and returns a mapped MolSysMT system. Set output_selection="all" to
    interpolate onto all source atoms. Set interpolation_scope="chain" or
    "component" to interpolate within MolSysMT groups and hold groups without
    anchors fixed during projection. Select refine="molsysmt" to minimize
    each prepared candidate through MolSysMT with its configured force field.
    The source needs compatible atomistic topology and chemical parameters.
    Clustering remains on the ENM node axis for both output resolutions.

    With ``dynamics_steps > 0``, minimize each selected representative with
    MolSysMT and run that many OpenMM Langevin steps. These final structures
    become the next generation's parents. The complete prepared source
    supplies the output atoms, reconstruction and mechanics. The original
    reference remains structure 0. Each representative receives its own
    velocity and integrator seeds. See ``parameters['dynamics']`` for the
    settings, final potential energies and minimization diagnostics.
    By default a finite minimization can proceed to dynamics without
    confirmed convergence. With ``require_convergence=True``, raise
    ``MinimizationConvergenceError`` before initializing velocities for the
    first representative with failed or unmeasured convergence. The exception
    carries its minimization report and the preceding dynamics records.
    Confirmed convergence at the iteration limit still permits integration.
    ``constraints`` selects the MolSysMT constraint recipe for this stage.
    An explicit nonperiodic ``openmm_system`` supplies its own mechanics
    and must use the prepared source atom order. ElastNetMT copies it and
    records its fingerprint. Constrained representatives store their
    MolSysMT minimization report, including the objective force measure
    and projected distance error.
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
    With a prepared density_map, score each output proposal before clustering.
    Random draws may use density_replacements additional attempts per parent.
    The result records the reference score and the fate of each scored proposal.
    With or without density selection, ``proposal_history`` records the scaled
    coefficients, parent, node displacement and outcome of each evaluated
    proposal. Set ``retain_proposal_coordinates=True`` to also save the
    coordinates before refinement and dynamics for each retained draw.
    This costs one extra output-sized coordinate array in the archive.
    Rejected or clustered-out proposals keep only their ledger entries.
    """
    from .density import DensityMap, _score_threshold

    minimum_density_score = _score_threshold(minimum_density_score)
    if density_map is not None and not isinstance(density_map, DensityMap):
        invalid("density_map", "a prepared DensityMap with explicit spatial units")
    if density_replacements and (
        density_map is None or relative_coefficients is not None
    ):
        invalid("density_replacements", "random proposals with a prepared density map")
    if clustering == "average":
        representative = "medoid" if representative is None else representative
    elif representative is not None:
        invalid("representative", "an average-linkage clustering rule")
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
    if require_convergence and not dynamics_steps:
        invalid("dynamics_steps", "a positive step count with require_convergence=True")
    if not dynamics_steps and (constraints is not None or openmm_system is not None):
        invalid(
            "dynamics_steps",
            "a positive step count for a supplied dynamics model or constraints",
        )
    if dynamics_steps:
        if dynamics_steps > 2**31 - 1 or not np.isfinite(dynamics_steps * time_step):
            invalid(
                "dynamics_steps",
                "an OpenMM step count with a finite duration",
            )
        if seed + 2 * generations * max_parents > 2**31 - 1:
            invalid(
                "seed",
                "a value allowing distinct positive OpenMM seeds for the schedule",
            )
        if output_selection is None:
            output_selection = "all"
    amplitude_nm = _positive_length(amplitude, "amplitude")
    radius = _positive_length(cluster_radius, "cluster_radius")
    rng = np.random.default_rng(seed)
    output, output_indices, output_nodes = _conformer_target(
        model, working, output_selection
    )
    context, dynamics = None, None
    if dynamics_steps:
        if len(output_indices) != msm.get(model.molecular_system, n_atoms=True):
            invalid(
                "output_selection",
                "all atoms of the prepared system for short dynamics",
            )
        context, dynamics = _prepare_representative_dynamics(
            output,
            dynamics_steps,
            mechanical_quantity(temperature, "temperature", "kelvin"),
            friction,
            time_step,
            force_tolerance,
            minimization_iterations,
            forcefield,
            implicit_solvent,
            refinement_platform,
            require_convergence=require_convergence,
            constraints=constraints,
            openmm_system=openmm_system,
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
        if hasattr(model, "crystal"):
            provenance["crystal"] = deepcopy(model.crystal)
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
            "environment_motion": model._environment_motion,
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
    originals = (
        [structures[0][output_positions]] if retain_proposal_coordinates else None
    )
    resolved_engine = None
    parent_ids = [0]
    lineage = [-1]
    generation_ids = [0]
    proposals_per_generation = []
    proposal_records = []
    minimized_proposals = False
    density_reference = (
        density_map._score(structures[0][output_positions])
        if density_map is not None
        else np.nan
    )
    for generation in range(1, generations + 1):
        batch = []
        passing_records = []
        passing_coordinates = []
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
                    for _ in range(samples_per_parent + density_replacements)
                )
            else:
                peaks = np.argmax(np.abs(modes), axis=0)
                signs = np.sign(modes[peaks, np.arange(len(values))]).astype(int)
                sizes = np.linalg.norm(modes, axis=0) / np.sqrt(model.n_nodes)
                modes = modes * signs
                draws = fixed_draws
            for coefficients in draws:
                shift = (modes @ coefficients).reshape(coordinates.shape)
                size = _rms(shift)
                if not 0 < size < np.inf:
                    invalid("model", "a finite, nonzero modal displacement")
                scale = amplitude_nm / size
                scaled_coefficients.append(coefficients * scale)
                if not rigid:
                    displacements.append(shift * scale)
            if rigid:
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
            admitted = 0
            for index, candidate in enumerate(candidates):
                if density_replacements and admitted == samples_per_parent:
                    break
                ledger = {
                    "proposal_index": len(proposal_records),
                    "generation": generation,
                    "parent_structure_index": parent,
                    "draw_index": index,
                    "scaled_modal_coefficients": scaled_coefficients[index].tolist(),
                    "node_rms_nm": _rms(candidate[node_positions] - coordinates),
                    "status": "clustered_out",
                }
                if fixed_draws is not None:
                    ledger.update(
                        mode_signs=signs.tolist(),
                        mode_rms=sizes.tolist(),
                        parent_mode_coefficients=(
                            scaled_coefficients[index] * signs * sizes / amplitude_nm
                        ).tolist(),
                    )
                proposal_records.append(ledger)
                if originals is not None:
                    original = candidate[output_positions].copy()
                if refine is not None:
                    candidate = _refine_frame(
                        target, candidate, refine, refinement_platform
                    )
                    ledger["refined_node_rms_nm"] = _rms(
                        candidate[node_positions] - coordinates
                    )
                    minimized_proposals = refine == "molsysmt"
                if density_map is not None:
                    score = density_map._score(candidate[output_positions])
                    ledger["score"] = float(score) if np.isfinite(score) else None
                    if ledger["score"] is None:
                        ledger["status"] = "undefined_density"
                        continue
                    if score < minimum_density_score:
                        ledger["status"] = "below_threshold"
                        continue
                    admitted += 1
                ledger["cluster_index"] = None
                passing_records.append(ledger)
                if originals is not None:
                    passing_coordinates.append(original)
                batch.append((parent, candidate))
        proposals_per_generation.append(len(batch))
        representatives = (
            _average_linkage_representatives(
                batch,
                node_positions,
                radius,
                max_parents,
                representative,
                records=passing_records,
            )
            if clustering == "average"
            else _leader_representatives(
                batch,
                rng.permutation(len(batch)),
                node_positions,
                radius,
                max_parents,
                passing_records,
            )
        )
        parent_ids = []
        for index in representatives:
            parent, candidate = batch[index]
            if dynamics is not None:
                candidate = _evolve_representative(
                    context,
                    candidate,
                    dynamics,
                    len(structures),
                    seed,
                    generation=generation,
                    parent=parent,
                )
                if density_map is not None:
                    score = density_map._score(candidate[output_positions])
                    ledger = passing_records[index]
                    ledger["post_dynamics_score"] = (
                        float(score) if np.isfinite(score) else None
                    )
            passing_records[index].update(
                status="retained", structure_index=len(structures)
            )
            parent_ids.append(len(structures))
            structures.append(candidate)
            if originals is not None:
                originals.append(passing_coordinates[index])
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
    sampling_methods = ["clustenm"]
    used_linkage = clustering == "average" and any(
        n > 1 for n in proposals_per_generation
    )
    integrated = dynamics is not None and bool(dynamics["records"])
    if rigid or used_linkage or integrated:
        sampling_methods.append("clustrtb_reference")
    if used_linkage or (
        clustering == "leader"
        and max_parents > 1
        and any(n > 1 for n in proposals_per_generation)
    ):
        sampling_methods.append(f"molsysmt:{msm.__version__}")
    if used_linkage:
        from scipy import __version__ as scipy_version

        sampling_methods.append(f"scipy:{scipy_version}")
        if representative == "prody" and not integrated:
            sampling_methods.append("clustenmd_selection")
    if integrated:
        sampling_methods.append("clustenmd")
    if integrated or minimized_proposals:
        import openmm

        version = openmm.__version__
        sampling_methods.extend(
            (
                "lbfgs",
                f"molsysmt:{msm.__version__}",
                f"openmm:{version}",
            )
        )
        if version.split(".", 1)[0] == "8":
            sampling_methods.append("openmm8")
    raw = None if originals is None else np.asarray(originals)
    if raw is not None:
        provenance["proposal_coordinates_digest"] = _proposal_digest(
            raw, output_indices, np.asarray(lineage), proposal_records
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
            "cutoff": _cutoff_record(model._network.cutoff),
            "random_bit_generator": type(rng.bit_generator).__name__,
            "generations": generations,
            "samples_per_parent": samples_per_parent,
            "max_parents": max_parents,
            "proposals_per_generation": proposals_per_generation,
            "proposal_history_version": 2 if fixed_draws is not None else 1,
            **(
                {
                    "density_selection": {
                        **density_map.parameters,
                        "minimum_score": minimum_density_score,
                        "filter_stage": "after refinement, before clustering and dynamics",
                        "reference_score": float(density_reference)
                        if np.isfinite(density_reference)
                        else None,
                        "replacement_budget_per_parent": density_replacements,
                        "proposals": proposal_records,
                    }
                }
                if density_map is not None
                else {"proposals": proposal_records}
            ),
            "clustering": clustering,
            **(
                {"representative": representative} if representative is not None else {}
            ),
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
            **({"dynamics": dynamics} if dynamics is not None else {}),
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
            *sampling_methods,
            *sorted(spectrum.methods),
            *interpolation_references(resolved_engine),
            *(density_map._citations() if density_map is not None else []),
        ),
        proposal_coordinates_nm=raw,
    )
