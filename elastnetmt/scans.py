"""Residue and pocket perturbation scans on an existing network."""

import json
from collections.abc import Mapping
from dataclasses import dataclass, field

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import compose_atom_maps
from ._private.arguments import invalid
from ._private.contacts import get_contacts
from ._private.engines import build_edge_operator, diagonalize_rust
from ._private.low_modes import (
    _ModeWindow,
    _sparse_errors,
    solve_low_modes,
    solve_schur_modes,
)
from ._private.network_analysis import (
    NetworkAnalysis,
    coordinates_axis,
    positions,
    write_result_archive,
)
from ._private.smonitor import DegenerateNetworkError, InvalidSpectrumError
from ._private.spectral import validate_spectrum
from ._pyunitwizard import puw
from .model import GaussianNetworkModel
from .springs import edge_weights, scalar

_SCAN_ARRAYS = (
    "mean_shift_percent",
    "percent_shifts",
    "match_indices",
    "match_overlaps",
    "mechanical_z",
    "hydrophobic_z",
    "score",
    "hydrophobicity",
)
_MODE_ARRAYS = ("percent_shifts", "match_indices", "match_overlaps")
_OPTIONAL_ARRAYS = ("hydrophobicity", "hydrophobic_z")


@dataclass(frozen=True)
class ModeShiftScan:
    """Matched mode shifts and population z scores in input target order."""

    targets: tuple
    mean_shift_percent: np.ndarray
    percent_shifts: np.ndarray
    match_indices: np.ndarray
    match_overlaps: np.ndarray
    mechanical_z: np.ndarray
    hydrophobic_z: np.ndarray | None
    score: np.ndarray
    attribution: dict
    parameters: dict = field(default_factory=dict)
    metadata: dict = field(default_factory=dict)
    target_atoms: tuple[tuple[int, ...], ...] = ()
    hydrophobicity: np.ndarray | None = None
    _reference: _ModeWindow | None = field(default=None, repr=False, compare=False)

    @property
    def ranking(self):
        """Return target labels ordered by decreasing score, with stable ties."""
        return tuple(self.targets[i] for i in np.argsort(-self.score, kind="stable"))

    def atom_indices_for(self, target):
        """Return the source atom indices for the target's modeled nodes."""
        if target not in self.targets or len(self.target_atoms) != len(self.targets):
            invalid("target", "a target with mapped atoms in this scan")
        return self.target_atoms[self.targets.index(target)]

    @signal(tags=["enm", "residues", "pockets"])
    @arg_digest()
    def aggregate_essa(self, pockets):
        """Summarize an ESSA scan over labeled sets of original group indices.

        Give a mapping from pocket labels to MolSysMT ``group_index`` values
        on the scan's source system. Each matching group has equal weight.
        Report the mean percent shift, the mean of the existing residue
        z scores, the scored group indices and any missing group indices.
        A pocket with no scored groups has None for both means. The original
        residue standardization is retained. This works on a reopened scan.
        """
        if self.attribution.get("operation") != "essa":
            invalid("scan", "an ESSA residue scan")
        if not isinstance(pockets, Mapping) or not pockets:
            invalid("pockets", "a nonempty mapping of labels to source group indices")
        rows = {int(group): row for row, group in enumerate(self.targets)}
        result = {}
        for label, membership in pockets.items():
            groups = positions(membership, "pockets")
            if (
                not isinstance(groups, np.ndarray)
                or not len(groups)
                or np.any(groups < 0)
                or len(set(groups)) != len(groups)
            ):
                invalid("pockets", "distinct nonnegative group indices for each pocket")
            scored, missing = [], []
            for group in groups.tolist():
                (scored if group in rows else missing).append(group)
            selected = [rows[group] for group in scored]
            result[label] = {
                "mean_shift_percent": (
                    float(self.mean_shift_percent[selected].mean()) if scored else None
                ),
                "mean_residue_z": float(self.score[selected].mean())
                if scored
                else None,
                "scored_group_indices": scored,
                "missing_group_indices": missing,
            }
        return result

    @signal(tags=["enm", "pockets", "response"])
    def perturbation_response(self, target=None, *, receivers=None, normalize=True):
        """Use the APOP reference modes to scan forces at a pocket's model nodes.

        target defaults to the first-ranked pocket. Receivers are model node
        positions or a MolSysMT selection. Save the returned PRS separately
        for later viewing. A loaded scan contains scores and memberships.
        """
        if self._reference is None:
            invalid("scan", "an in-memory pocket scan with retained reference modes")
        label = self.ranking[0] if target is None else target
        node_positions = {
            atom: i for i, atom in enumerate(self._reference.atom_indices)
        }
        sources = [node_positions[atom] for atom in self.atom_indices_for(label)]
        response = self._reference.perturbation_response(
            sources, receivers, normalize=normalize
        )
        response.metadata["pocket_target"] = (
            int(label) if isinstance(label, (int, np.integer)) else str(label)
        )
        return response

    def save(self, path):
        """Save scores, memberships and provenance with string or integer labels."""
        targets = [
            int(target) if isinstance(target, np.integer) else target
            for target in self.targets
        ]
        if any(type(target) not in (int, str) for target in targets):
            invalid("targets", "string or integer labels for a saved scan")
        arrays = {name: getattr(self, name) for name in _SCAN_ARRAYS}
        for name in _OPTIONAL_ARRAYS:
            if arrays[name] is None:
                arrays[name] = np.empty(0)
        write_result_archive(
            path,
            {
                "schema": "elastnetmt.mode_shift_scan@1",
                "targets": targets,
                "target_atoms": self.target_atoms,
                "parameters": self.parameters,
                "attribution": self.attribution,
                "model": self.metadata,
            },
            **arrays,
        )

    @classmethod
    def load(cls, path):
        """Restore a scan and its original attribution without an eigensolve."""
        with np.load(path, allow_pickle=False) as archive:
            if set(archive.files) != {*_SCAN_ARRAYS, "metadata"}:
                invalid("path", "the fields of an ElastNetMT mode shift archive")
            data = json.loads(archive["metadata"].item())
            arrays = {name: archive[name] for name in _SCAN_ARRAYS}
        if (
            not isinstance(data, dict)
            or data.get("schema") != "elastnetmt.mode_shift_scan@1"
        ):
            invalid("path", "the elastnetmt.mode_shift_scan@1 format")
        targets = data.get("targets")
        memberships = data.get("target_atoms")
        if (
            not isinstance(targets, list)
            or not targets
            or any(type(label) not in (str, int) for label in targets)
            or len(set(targets)) != len(targets)
            or not isinstance(memberships, list)
            or len(memberships) not in (0, len(targets))
            or any(
                not isinstance(axis, list)
                or not axis
                or any(type(atom) is not int or atom < 0 for atom in axis)
                or len(set(axis)) != len(axis)
                for axis in memberships
            )
            or any(
                not isinstance(data.get(key), dict)
                for key in ("model", "parameters", "attribution")
            )
        ):
            invalid("path", "consistent scan labels, atom mappings and metadata")
        if memberships:
            node_map = data["model"].get("node_map")
            atoms = node_map.get("atom_index") if isinstance(node_map, dict) else None
            if not isinstance(atoms, list) or any(
                type(atom) is not int or atom < 0 for atom in atoms
            ):
                invalid("path", "the source atom axis of the saved model")
            atom_set = set(atoms)
            if len(atom_set) != len(atoms) or any(
                not atom_set.issuperset(axis) for axis in memberships
            ):
                invalid("path", "scan memberships on the saved model atom axis")
        shape = arrays["percent_shifts"].shape
        if (
            len(shape) != 2
            or shape[0] != len(targets)
            or shape[1] == 0
            or arrays["match_indices"].dtype.kind not in "iu"
            or np.any(arrays["match_indices"] < 0)
        ):
            invalid("path", "ordered target and mode axes in the scan")
        for name, values in arrays.items():
            if name in _OPTIONAL_ARRAYS and values.shape == (0,):
                arrays[name] = None
                continue
            expected = shape if name in _MODE_ARRAYS else (len(targets),)
            if (
                values.shape != expected
                or values.dtype.kind not in "iuf"
                or not np.isfinite(values).all()
            ):
                invalid("path", "finite scan arrays on their declared axes")
        return cls(
            targets=tuple(targets),
            **arrays,
            attribution=data["attribution"],
            parameters=data["parameters"],
            metadata=data["model"],
            target_atoms=tuple(map(tuple, memberships)),
        )


def standard_scores(values):
    """Use the population SD and report a constant cohort as neutral."""
    centered = values - values.mean()
    deviation = np.sqrt(np.mean(centered**2))
    return centered / deviation if deviation > 0 else np.zeros_like(values)


def _modes(model, reference_modes, candidate_modes):
    if not isinstance(model, NetworkAnalysis):
        invalid("model", "a solved or solvable elastic network")
    model._solve()
    positive = np.flatnonzero(model._eigenvalues > 0)
    if not len(positive):
        invalid("model", "a network with a nonempty positive spectrum")
    if candidate_modes < reference_modes:
        invalid("candidate_modes", "at least as many as reference_modes")
    axis = positive[:reference_modes]
    return model._eigenvalues[axis], model._eigenvectors[:, axis]


def _positive_modes(matrix, name):
    values, vectors = diagonalize_rust(matrix)
    values, vectors = validate_spectrum(
        values,
        vectors,
        expected_zero_modes=0,
        allow_extra_zero_modes=True,
        allow_empty=True,
        model=name,
    )
    positive = values > 0
    return values[positive], vectors[:, positive]


def _shifts(values, vectors, operator, candidate_modes, name):
    candidate, basis = _positive_modes(operator, name)
    return _matched_shifts(
        values, vectors, candidate[:candidate_modes], basis[:, :candidate_modes]
    )


def _matched_shifts(values, vectors, candidate, basis, matching="one-to-one"):
    from . import _rust

    if len(candidate) < len(values):
        invalid(
            "candidate_modes", "enough positive perturbed modes to match the reference"
        )
    if matching == "one-to-one":
        match, overlap = _rust.match_modes(vectors, basis)
    else:
        absolute = np.abs(_rust.covariance(vectors.T, basis.T))
        match = absolute.argmax(axis=1)
        overlap = absolute[np.arange(len(match)), match]
    return (candidate[match] / values - 1) * 100, match, overlap


def _result(
    model,
    method,
    targets,
    all_matches,
    hydro=None,
    *,
    parameters=None,
    citations=(),
    target_axes=(),
    mode_window=None,
):
    shifts, matches, overlaps = map(np.stack, zip(*all_matches, strict=True))
    mean = shifts.mean(axis=1)
    mechanical = standard_scores(mean)
    raw_hydrophobic = None if hydro is None else np.asarray(hydro, dtype=float)
    hydrophobic = None if raw_hydrophobic is None else standard_scores(raw_hydrophobic)
    score = mechanical if hydrophobic is None else 0.5 * (mechanical + hydrophobic)
    model_metadata = (model if mode_window is None else mode_window)._model_metadata()
    return ModeShiftScan(
        tuple(targets),
        mean,
        shifts,
        matches,
        overlaps,
        mechanical,
        hydrophobic,
        score,
        model._credit(method.lower(), method, *citations),
        {} if parameters is None else parameters,
        model_metadata,
        tuple(tuple(model.atom_indices[axis].tolist()) for axis in target_axes),
        raw_hydrophobic,
        mode_window,
    )


def _pocket_axis(model, pocket, checked_sources, groups):
    if not hasattr(pocket, "atom_indices"):
        return model._axis(pocket, "pockets")
    source = pocket.molecular_system
    if source is None:
        invalid("pockets", "TopoMT pockets attached to their source molecular system")
    context = pocket.topography.input_context
    structure_index = (context.structure_index or 0) if context is not None else 0
    key = (id(source), structure_index)
    if key not in checked_sources:
        comparison_source = source
        if msm.get_form(source) == "file:pdb":
            comparison_source = msm.convert(
                source,
                to_form="molsysmt.MolSys",
                structure_indices=structure_index,
                get_missing_bonds=False,
            )
            structure_index = 0
        if not msm.compare(
            model.molecular_system,
            comparison_source,
            structure_indices=0,
            structure_indices_2=structure_index,
            atom_id=True,
            atom_name=True,
            group_index=True,
            chain_index=True,
            coordinates=True,
        ):
            invalid(
                "pockets",
                "TopoMT pockets mapped to the model source and reference structure",
            )
        checked_sources[key] = source
    return model._axis(
        np.flatnonzero(
            np.isin(groups[model.atom_indices], groups[pocket.atom_indices])
        ),
        "pockets",
    )


def _pocket_hydrophobicity(pocket):
    field = "local_hydrophobic_density_score"
    measure = getattr(pocket, "external_measurements", {}).get(field)
    return (
        measure.original_value if measure is not None else getattr(pocket, field, None)
    )


_APOP_PRESETS = {
    "reference": (5, 9, "independent"),
    "published": (5, 15, "independent"),
    "elastnetmt": (5, 15, "one-to-one"),
}


@signal(tags=["enm", "pockets"])
@arg_digest()
def scan_pockets(
    model,
    pockets,
    *,
    hydrophobicity=None,
    pocket_spring=10.0,
    reference_modes=5,
    candidate_modes=15,
    sparse=False,
    eigen_tolerance=1e-8,
    max_iterations=100,
    matching="one-to-one",
    solver="shift-invert",
    apop_preset=None,
):
    """Rank fixed pockets by APOP-style GNM perturbation.

    pockets maps a label to a node selection, or supplies a TopoMT Topography.
    For each pocket, set the weight of every internal pair to pocket_spring,
    adding absent springs. Match soft modes by maximum one-to-one absolute
    overlap by default. The independent option reproduces the reference
    program's matching rule, with repeated candidate modes permitted.
    With sparse=True, both mode windows must fall below the positive spectrum
    size. Select solver="lanczos" to apply the sparse operator directly in
    both solves. Each perturbed spectrum is independently certified.
    An explicit hydrophobicity map must cover the entire cohort. TopoMT
    fpocket inputs use the original local hydrophobic density field.
    The result retains the reference window for pocket perturbation response.
    The reference, published and elastnetmt presets set the pocket spring to
    10 and select the matching window. Reference and published use independent
    matching on an isolated unit-spring C-alpha graph. Use a 10 Å cutoff for
    the program default. The supplied model fixes the cutoff.
    """
    if not isinstance(model, GaussianNetworkModel):
        invalid("model", "a GaussianNetworkModel for APOP-style scoring")
    if apop_preset is not None:
        reference_modes, candidate_modes, matching = _APOP_PRESETS[apop_preset]
        pocket_spring = 10.0
        if apop_preset in ("reference", "published"):
            cutoff = model._network.cutoff
            atoms = model.node_map()
            if (
                model._network.periodic
                or isinstance(cutoff, str)
                or not np.all(model._weights == 1)
                or not np.all(np.asarray(atoms["atom_name"]) == "CA")
                or len(np.unique(atoms["group_index"])) != model.n_nodes
            ):
                invalid(
                    "model",
                    "an isolated unit-spring model with a finite cutoff and one C-alpha per group",
                )
            if not np.isfinite(float(puw.get_value(cutoff, to_unit="nm"))):
                invalid("model", "a finite distance cutoff for the APOP graph")
    if not hasattr(pockets, "items"):
        invalid("pockets", "a labeled mapping or a TopoMT Topography")
    items = list(pockets.items())
    if not items:
        invalid("pockets", "at least one pocket")
    weight = scalar(pocket_spring, "pocket_spring")
    if weight <= 0:
        invalid("pocket_spring", "a positive spring weight")
    if candidate_modes < reference_modes:
        invalid("candidate_modes", "at least as many as reference_modes")
    if not sparse and solver == "lanczos":
        invalid("solver", "sparse=True when selecting lanczos")
    if sparse:
        if candidate_modes >= model.n_nodes - 1:
            invalid(
                "candidate_modes",
                "fewer than n_nodes - 1 modes for a sparse pocket scan",
            )
        window = solve_low_modes(
            model, reference_modes, eigen_tolerance, max_iterations, solver=solver
        )
        values, vectors = window._eigenvalues, window._eigenvectors
        with _sparse_errors(model) as native:
            solver = native.SparsePocketSolver(
                model.n_nodes,
                model._network.edges,
                model._weights,
                weight,
                candidate_modes,
                eigen_tolerance,
                max_iterations,
                solver == "lanczos",
            )
        symbolic_reuses = 0
        inverse_applications = 0
        operator_applications = 0
    else:
        values, vectors = _modes(model, reference_modes, candidate_modes)
        reference = model.get_force_constant_matrix()
        window = _ModeWindow(
            model,
            values,
            vectors,
            int(np.count_nonzero(model._eigenvalues == 0)),
            model.solver_used,
        )
    checked = {}
    groups = None
    if any(hasattr(pocket, "atom_indices") for _, pocket in items):
        groups = np.asarray(
            msm.get(model.molecular_system, element="atom", group_index=True)
        )
    all_matches = []
    axes = []
    inferred_hydro = []
    for label, pocket in items:
        axis = _pocket_axis(model, pocket, checked, groups)
        axes.append(axis)
        if sparse:
            try:
                with _sparse_errors(model):
                    result = solver.solve(np.asarray(axis, dtype=np.int64))
            except InvalidSpectrumError as error:
                error.add_note(f"Pocket {label!r}")
                raise
            candidate, basis = result["eigenvalues"], result["vectors"]
            symbolic_reuses += result["reused_symbolic"]
            inverse_applications += result["inverse_applications"]
            operator_applications += result["operator_applications"]
        else:
            left, right = np.triu_indices(len(axis), 1)
            i, j = axis[left], axis[right]
            delta = weight + reference[i, j]
            operator = reference.copy()
            operator[i, j] -= delta
            operator[j, i] -= delta
            np.add.at(operator, (i, i), delta)
            np.add.at(operator, (j, j), delta)
            candidate, basis = _positive_modes(operator, "APOP")
        all_matches.append(
            _matched_shifts(
                values,
                vectors,
                candidate[:candidate_modes],
                basis[:, :candidate_modes],
                matching,
            )
        )
        inferred_hydro.append(_pocket_hydrophobicity(pocket))
    labels = [label for label, _ in items]
    descriptor = None
    if hydrophobicity is not None:
        if not isinstance(hydrophobicity, Mapping) or set(hydrophobicity) != set(
            labels
        ):
            invalid("hydrophobicity", "one value for every pocket label")
        hydro = [scalar(hydrophobicity[label], "hydrophobicity") for label in labels]
        descriptor = "explicit"
    elif all(value is not None for value in inferred_hydro):
        hydro = [scalar(value, "hydrophobicity") for value in inferred_hydro]
        descriptor = "local_hydrophobic_density_score"
    elif any(value is not None for value in inferred_hydro):
        invalid("hydrophobicity", "the same defined descriptor for the entire cohort")
    else:
        hydro = None
    return _result(
        model,
        "APOP",
        labels,
        all_matches,
        hydro,
        parameters={
            "solver": window.solver_used if sparse else "dense",
            "matching": matching,
            **({"apop_preset": apop_preset} if apop_preset is not None else {}),
            "reference_modes": len(values),
            "candidate_modes": candidate_modes,
            "pocket_spring": weight,
            "hydrophobic_descriptor": descriptor,
            **(
                {
                    "eigen_tolerance": eigen_tolerance,
                    "max_iterations": max_iterations,
                    "reference_ordering": window.diagnostics.factor_ordering,
                    "candidate_ordering": "amd",
                    "candidate_symbolic_reuses": symbolic_reuses,
                    "candidate_inverse_applications": inverse_applications,
                    "candidate_operator_applications": operator_applications,
                }
                if sparse
                else {}
            ),
        },
        citations=window._solver_citations() if sparse else (),
        target_axes=axes,
        mode_window=window,
    )


@signal(tags=["enm", "residues"])
@arg_digest()
def scan_residues(
    model,
    nodes=None,
    *,
    reference_modes=10,
    candidate_modes=15,
    sparse=False,
    eigen_tolerance=1e-8,
    max_iterations=100,
):
    """Calculate ESSA mode shifts on a one-C-alpha-per-residue GNM or ANM.

    The input network defines the reference nodes, cutoff and spring law.
    Augment each scanned residue separately with its observed heavy atoms and
    relax back to the reference node set before matching modes. Targets are
    MolSysMT group indices, including distinct groups with repeated PDB IDs.
    Select sparse=True for a finite-cutoff GNM or ANM to certify partial
    spectra by implicit Schur reduction. Environment zero modes must be
    decoupled from the retained nodes.
    """
    from .model import AnisotropicNetworkModel

    if type(model) not in (GaussianNetworkModel, AnisotropicNetworkModel):
        invalid("model", "a GNM or ANM reference for heavy-atom augmentation")
    parameters = {"candidate_modes": candidate_modes}
    citations = []
    if sparse:
        if (
            not reference_modes
            <= candidate_modes
            < (model.n_nodes - 1) * model._components
        ):
            invalid(
                "candidate_modes",
                "at least reference_modes within a partial positive spectrum",
            )
        reference = solve_low_modes(
            model, reference_modes, eigen_tolerance, max_iterations
        )
        values, vectors = reference._eigenvalues, reference._eigenvectors
        citations.extend(reference._solver_citations())
        parameters.update(
            reference_solver=reference.solver_used,
            eigen_tolerance=eigen_tolerance,
            max_iterations=max_iterations,
        )
    else:
        values, vectors = _modes(model, reference_modes, candidate_modes)
    source = model.molecular_system
    ca_atoms = msm.select(source, selection='atom_name == "CA"')
    if not np.isin(model.atom_indices, ca_atoms).all():
        invalid("model", "a C-alpha network for ESSA")
    all_groups = np.asarray(msm.get(source, element="atom", group_index=True))
    groups = all_groups[model.atom_indices]
    if len(set(groups)) != len(groups):
        invalid("model", "at most one C-alpha per residue")
    heavy = np.asarray(msm.select(source, selection='atom_type != "H"'), dtype=np.int64)
    axis = model._axis(nodes)
    targets = groups[axis]
    spring = model._network.spring_context or model._network.spring
    all_matches = []
    for group in targets:
        additional = heavy[
            (all_groups[heavy] == group) & ~np.isin(heavy, model.atom_indices)
        ]
        if len(additional) == 0:
            all_matches.append(
                (np.zeros(len(values)), np.arange(len(values)), np.ones(len(values)))
            )
            continue
        selection = np.concatenate((model.atom_indices, additional))
        augmentation = _prepare_augmentation(
            model, source, selection, model.atom_indices, spring
        )
        if sparse:
            try:
                candidate = solve_schur_modes(
                    model,
                    augmentation,
                    candidate_modes,
                    eigen_tolerance,
                    max_iterations,
                )
            except (DegenerateNetworkError, InvalidSpectrumError) as error:
                error.add_note(f"ESSA group {group}")
                raise
            all_matches.append(
                _matched_shifts(
                    values, vectors, candidate._eigenvalues, candidate._eigenvectors
                )
            )
            parameters["candidate_solver"] = candidate.solver_used
            for method in candidate._solver_citations():
                if method not in citations:
                    citations.append(method)
        else:
            effective = _relaxed_operator(model, augmentation)
            all_matches.append(
                _shifts(values, vectors, effective, candidate_modes, "ESSA")
            )
    parameters["reference_modes"] = len(values)
    return _result(
        model,
        "ESSA",
        targets.tolist(),
        all_matches,
        parameters=parameters,
        citations=citations,
        target_axes=axis[:, None],
    )


def _prepare_augmentation(model, source, selection, retained_atoms, spring):
    """Get the augmented springs and map the retained atom order to nodes."""
    prepared = get_contacts(
        source,
        selection,
        cutoff=model.cutoff,
        pbc=model.pbc,
        directional=model._components == 3,
    )
    weights = edge_weights(
        spring, prepared.distances, prepared.atom_indices[prepared.edges], source
    )
    index = {atom: pos for pos, atom in enumerate(prepared.atom_indices)}
    retained = np.array([index[atom] for atom in retained_atoms], dtype=np.int64)
    return prepared, weights, retained


def _relaxed_operator(model, augmentation):
    """Assemble the dense Schur complement on the retained node axis."""
    from . import _rust

    prepared, weights, retained = augmentation
    components = model._components
    operator = build_edge_operator(
        len(prepared.atom_indices),
        prepared.edges,
        prepared.edge_vectors,
        weights,
        components,
    )
    effective, _ = _rust.relax(operator, coordinates_axis(retained, components))
    return effective


@dataclass(frozen=True)
class RotamerScan:
    """Mean changes in mean-square fluctuation for each declared rotamer group."""

    targets: tuple
    atom_indices: np.ndarray
    reference_fluctuations: np.ndarray
    mean_fluctuations: np.ndarray
    scores: np.ndarray
    attribution: dict
    rotamer_counts: tuple[int, ...] = ()
    n_modes: int | str = "all"
    preparation: dict = field(default_factory=dict)

    @property
    def mean_changes(self):
        """Return the raw mean of reference minus perturbed fluctuations."""
        return (self.reference_fluctuations - self.mean_fluctuations).mean(axis=1)


def _rotamer_nodes(model, candidate, atom_map):
    if (
        not isinstance(candidate, NetworkAnalysis)
        or candidate._components != model._components
    ):
        invalid("variants", "elastic networks with the reference component count")
    if atom_map is None:
        if not np.array_equal(candidate.atom_indices, model.atom_indices):
            invalid(
                "variants",
                "the ordered reference atom axis or an explicit MolSysMT atom map",
            )
        return None

    mapping = compose_atom_maps([atom_map])
    if mapping["n_source_atoms"] != msm.get(
        model.molecular_system, n_atoms=True
    ) or mapping["n_output_atoms"] != msm.get(candidate.molecular_system, n_atoms=True):
        invalid(
            "variants", "a MolSysMT atom map from the reference to the candidate system"
        )
    output = mapping["source_to_output_atom_indices"][model.atom_indices]
    candidate_nodes = {atom: index for index, atom in enumerate(candidate.atom_indices)}
    if set(output) != candidate_nodes.keys():
        invalid(
            "variants",
            "an atom map carrying every reference node onto the candidate nodes",
        )
    return [candidate_nodes[atom] for atom in output]


@signal(tags=["enm", "residues"])
@arg_digest()
def scan_rotamers(model, variants, *, n_modes="all"):
    """Run the fluctuation scan of ESSA2 on caller-prepared, mapped models.

    Variants maps each full residue identity to a sequence of prepared networks
    or pairs of (network, MolSysMT atom map). Supply a map from the reference
    molecular system to the candidate when preparation changes atom indices
    or order. Direct networks must use the same ordered atom indices. Every
    candidate must have the reference component count; reduce an augmented
    network back to its retained nodes before passing it here.

    The result retains raw mean changes and population z scores. A constant
    set of mean changes has neutral z scores. The selected positive mode
    window is used in each network.
    """
    return _scan_rotamers(model, variants, n_modes, "scan_rotamers")


def _scan_rotamers(
    model, variants, n_modes, operation, *, methods=(), preparation=None
):
    if (
        not isinstance(model, NetworkAnalysis)
        or not isinstance(variants, Mapping)
        or not variants
    ):
        invalid(
            "variants", "a nonempty mapping from residue identities to prepared models"
        )
    reference = model.get_fluctuations(n_modes=n_modes)
    rows = []
    counts = []
    references = [*model._citations(), *methods]
    for ensemble in variants.values():
        profiles = []
        for variant in ensemble:
            candidate, atom_map = (
                variant
                if isinstance(variant, tuple) and len(variant) == 2
                else (variant, None)
            )
            nodes = _rotamer_nodes(model, candidate, atom_map)
            profiles.append(candidate.get_fluctuations(nodes, n_modes=n_modes))
            references.extend(candidate._citations())
        if not profiles:
            invalid("variants", "at least one prepared rotamer per residue")
        rows.append(np.mean(profiles, axis=0))
        counts.append(len(profiles))
    means = np.stack(rows)
    return RotamerScan(
        tuple(variants),
        model.atom_indices.copy(),
        reference,
        means,
        standard_scores((reference - means).mean(axis=1)),
        record(operation, [*references, "ESSA", "ESSA2"]),
        tuple(counts),
        n_modes,
        {} if preparation is None else preparation,
    )
