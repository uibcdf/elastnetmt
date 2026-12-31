"""Compare prepared ENM contact graphs and replay local spring changes."""

from collections.abc import Mapping
from copy import copy
from dataclasses import dataclass
from typing import NamedTuple

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import digest_n_modes, integer, invalid
from ._private.contact_graph import atom_correspondence, check_graph, graph_digest
from ._private.contacts import pair_vectors
from ._private.network_analysis import coordinates_axis, write_result_archive
from ._private.smonitor import (
    ArgumentError,
    DegenerateNetworkError,
    InvalidSpectrumError,
)
from .model import AnisotropicNetworkModel, GaussianNetworkModel
from .springs import scalar

_MODELS = (GaussianNetworkModel, AnisotropicNetworkModel)
_UNITS = {
    "weights": "dimensionless",
    "relative_fluctuations": "inverse model spring units",
}


def _model(value, name):
    if type(value) not in _MODELS or value._network.periodic:
        invalid(name, "a nonperiodic central-spring GNM or ANM")


def _pair(a, b):
    return (a, b) if a < b else (b, a)


def _weights_by_pair(edges, weights):
    return {
        _pair(int(i), int(j)): float(w)
        for (i, j), w in zip(edges, weights, strict=True)
    }


def _overrides(changes, atoms):
    """Validate undirected edges before modifying a detached network."""
    if not isinstance(changes, Mapping):
        invalid("changes", "a mapping from original atom pairs to absolute weights")
    nodes = set(atoms.tolist())
    edits = {}
    for key, value in changes.items():
        if not isinstance(key, tuple) or len(key) != 2:
            invalid("changes", "pairs of original atom indices")
        i, j = (integer(atom, "changes") for atom in key)
        pair = _pair(i, j)
        weight = scalar(value, "changes")
        if i == j or i not in nodes or j not in nodes or pair in edits or weight < 0:
            invalid(
                "changes",
                "distinct undirected node pairs and nonnegative spring weights",
            )
        edits[pair] = weight
    return edits


def _edited_network(model, edits):
    """Retain prepared springs, geometry and order on every surviving edge."""
    result = model._isolated_subgraph(np.arange(model.n_nodes))
    graph = result._network
    positions = {int(atom): i for i, atom in enumerate(result.atom_indices)}
    pending = {
        _pair(positions[i], positions[j]): weight for (i, j), weight in edits.items()
    }
    for k, (i, j) in enumerate(graph.edges):
        if (i, j) in pending:
            result._weights[k] = pending.pop((i, j))
    keep = result._weights > 0
    if not keep.any() and not any(pending.values()):
        invalid("changes", "at least one surviving spring")
    result._weights = result._weights[keep]
    graph.edges = graph.edges[keep]
    graph.distances = graph.distances[keep]
    if graph.edge_vectors is not None:
        graph.edge_vectors = graph.edge_vectors[keep]
    if pending:
        if not all(pending.values()):
            invalid("changes", "an existing spring for each removal")
        # An explicitly added spring may be beyond the original cutoff.
        extra = np.asarray(list(pending), dtype=np.int64)
        i, j = extra.T
        expected = graph.coordinates[j] - graph.coordinates[i]
        vectors = pair_vectors(
            result.molecular_system, graph.atom_indices[extra], expected, periodic=False
        )
        if not np.allclose(vectors, expected, rtol=1e-10, atol=1e-12):
            invalid("model", "unchanged prepared coordinates for added springs")
        graph.edges = np.vstack((graph.edges, extra))
        graph.distances = np.concatenate(
            (graph.distances, np.linalg.norm(vectors, axis=1))
        )
        if graph.edge_vectors is not None:
            graph.edge_vectors = np.vstack((graph.edge_vectors, vectors))
        result._weights = np.concatenate((result._weights, list(pending.values())))
    return result


def _status(before, after):
    if before == 0:
        return "gained"
    if after == 0:
        return "lost"
    if before == after:
        return "unchanged"
    return "strengthened" if after > before else "weakened"


def _union(reference, variant, mapping):
    """Visit comparable edges once and keep unmapped edges in their own graph."""
    inverse = {v: k for k, v in mapping.items()}
    for (i, j), before in reference.items():
        if i not in mapping or j not in mapping:
            yield (i, j), None, before, None, "unmapped_reference"
            continue
        pair = _pair(mapping[i], mapping[j])
        after = variant.get(pair, 0.0)
        yield (i, j), pair, before, after, _status(before, after)
    for (i, j), after in variant.items():
        if i not in inverse or j not in inverse:
            yield None, (i, j), None, after, "unmapped_variant"
            continue
        pair = _pair(inverse[i], inverse[j])
        if pair not in reference:
            yield pair, (i, j), 0.0, after, "gained"


@dataclass(frozen=True)
class ContactChangeComparison:
    """Prepared edge weights and relative fluctuations on matched reporters.

    Edge arrays use each model's original atom indices. The rows and columns
    of both fluctuation matrices follow ``reference_atoms``. An unmapped
    reporter retains its reference values and has NaN in the variant matrix.
    Metadata preserve both native node axes, structures and spring settings.
    """

    reference_atoms: np.ndarray
    atom_map: dict
    reference_edges: np.ndarray
    reference_weights: np.ndarray
    variant_edges: np.ndarray
    variant_weights: np.ndarray
    reference_relative_fluctuations: np.ndarray
    variant_relative_fluctuations: np.ndarray
    reference_metadata: dict
    variant_metadata: dict
    n_modes: int | str
    attribution: dict

    _schema = "elastnetmt.contact_changes@1"
    _arrays = (
        "reference_atoms",
        "reference_edges",
        "reference_weights",
        "variant_edges",
        "variant_weights",
        "reference_relative_fluctuations",
        "variant_relative_fluctuations",
    )

    @property
    def variant_atoms(self):
        """Original variant atom per reference reporter, or -1 if unmapped."""
        return np.asarray(
            [self.atom_map.get(i, -1) for i in self.reference_atoms], dtype=np.int64
        )

    @property
    def delta(self):
        """Variant minus reference mean-square relative displacement for each pair."""
        return self.variant_relative_fluctuations - self.reference_relative_fluctuations

    def _edges(self):
        return _union(
            _weights_by_pair(self.reference_edges, self.reference_weights),
            _weights_by_pair(self.variant_edges, self.variant_weights),
            self.atom_map,
        )

    def rows(self):
        """Yield contacts in the union with weights and optional reporter changes.

        Pairs use original atom indices sorted within each model. Missing
        correspondence is reported as None. A mapped absent edge has weight
        zero. The mechanical change is available when both ends are reporters.
        """
        position = {atom: i for i, atom in enumerate(self.reference_atoms)}
        for ref, var, before, after, status in self._edges():
            comparable = ref is not None and var is not None
            change = None
            if comparable and all(i in position for i in ref):
                index = position[ref[0]], position[ref[1]]
                change = float(
                    self.variant_relative_fluctuations[index]
                    - self.reference_relative_fluctuations[index]
                )
            yield dict(
                reference_pair=ref,
                variant_pair=var,
                status=status,
                reference_weight=before,
                variant_weight=after,
                delta_weight=after - before if comparable else None,
                delta_relative_fluctuation=change,
            )

    @property
    def changes(self):
        """Absolute variant weights for changed mapped pairs on the reference axis."""
        return {
            ref: after
            for ref, var, before, after, _ in self._edges()
            if ref is not None and var is not None and before != after
        }

    def summary(self):
        """Count edges and sum increases and decreases as separate positive amounts."""
        result = dict(
            gained=0,
            lost=0,
            strengthened=0,
            weakened=0,
            unchanged=0,
            unmapped_reference=0,
            unmapped_variant=0,
        )
        up = down = 0.0
        for _, _, before, after, status in self._edges():
            result[status] += 1
            if before is not None and after is not None:
                up += max(after - before, 0.0)
                down += max(before - after, 0.0)
        return dict(
            **result,
            weight_increase=up,
            weight_decrease=down,
            net_weight_change=up - down,
        )

    def _check(self):
        """Check the archived contact graphs, atom map and measured support."""
        ref = _check_model(
            self.reference_metadata, self.reference_edges, self.reference_weights
        )
        var = _check_model(
            self.variant_metadata, self.variant_edges, self.variant_weights
        )
        mapping = atom_correspondence(ref, var, self.atom_map)
        if (
            "alignment_atoms" in self.reference_metadata
            or "alignment_atoms" in self.variant_metadata
        ):
            alignment = atom_axis(self.reference_metadata.get("alignment_atoms"))
            other_alignment = atom_axis(self.variant_metadata.get("alignment_atoms"))
            if (
                self.reference_metadata["type"] != "AnisotropicNetworkModel"
                or len(alignment) < 3
                or [mapping.get(i) for i in alignment] != other_alignment.tolist()
            ):
                invalid("path", "the same mapped rigid-motion reference on both ANMs")
        axis = atom_axis(self.reference_atoms)
        other = self.variant_atoms
        present = other >= 0
        fixed = "contact_overrides" in self.variant_metadata
        operation = "perturb_contacts" if fixed else "compare_contact_changes"
        if (
            self.reference_metadata["type"] != self.variant_metadata["type"]
            or not np.isin(axis, ref).all()
            or present.sum() < 2
            or self.reference_metadata.get("reporter_atoms") != axis.tolist()
            or self.variant_metadata.get("reporter_atoms") != other[present].tolist()
            or not isinstance(self.attribution, dict)
            or self.attribution.get("operation") != operation
        ):
            invalid(
                "path",
                "compatible models, mapped reporters and recorded method credits",
            )
        _check_matrix(
            self.reference_relative_fluctuations, np.ones(len(axis), dtype=bool)
        )
        _check_matrix(self.variant_relative_fluctuations, present)
        count = digest_n_modes(self.n_modes)
        for metadata, atoms in (
            (self.reference_metadata, ref),
            (self.variant_metadata, var),
        ):
            available = (
                len(atoms) - 1
                if metadata["type"] == "GaussianNetworkModel"
                else 3 * len(atoms) - 6
            )
            complete = count == "all" or count == available
            if (count != "all" and count > available) or metadata.get("spectrum") != (
                "complete" if complete else "partial"
            ):
                invalid("path", "a consistent positive-mode window")
        if fixed:
            entries = self.variant_metadata["contact_overrides"]
            if (
                not isinstance(entries, list)
                or any(
                    not isinstance(row, list)
                    or len(row) != 3
                    or any(type(i) is not int for i in row[:2])
                    for row in entries
                )
                or not np.array_equal(ref, var)
                or any(i != j for i, j in mapping.items())
                or len(mapping) != len(ref)
                or any(
                    self.reference_metadata[key] != self.variant_metadata[key]
                    for key in (
                        "source_frame",
                        "source_chemical_state_index",
                        "coordinate_digest_nm",
                        "cutoff",
                        "spring",
                        "node_map",
                    )
                )
            ):
                invalid("path", "a fixed geometry with the original node identities")
            edits = _overrides({(i, j): w for i, j, w in entries}, ref)
            expected = _weights_by_pair(self.reference_edges, self.reference_weights)
            if len(edits) != len(entries) or any(
                w == 0 and pair not in expected for pair, w in edits.items()
            ):
                invalid("path", "distinct contact overrides on the prepared graph")
            expected.update(edits)
            active = {k: v for k, v in expected.items() if v > 0}
            if active != _weights_by_pair(self.variant_edges, self.variant_weights):
                invalid("path", "the contact weights from the recorded intervention")

    def save(self, path):
        """Save both weighted graphs and the measured matrices to a new NPZ file."""
        arrays, meta = self._archive_data()
        write_result_archive(path, meta, **arrays)

    def _archive_data(self):
        self._check()
        meta = dict(
            schema=self._schema,
            units=_UNITS,
            n_modes=self.n_modes,
            reference=self.reference_metadata,
            variant=self.variant_metadata,
            attribution=self.attribution,
        )
        arrays = dict(
            reference_map=np.asarray(list(self.atom_map)),
            variant_map=np.asarray(list(self.atom_map.values())),
            **{name: getattr(self, name) for name in self._arrays},
        )
        return arrays, meta

    _fields = (*_arrays, "reference_map", "variant_map")

    @classmethod
    def load(cls, path):
        """Validate a saved comparison without solving the graphs or recording uses."""
        arrays, meta = read_numeric_archive(path, cls._schema, cls._fields)
        return cls._from_archive(arrays, meta)

    @classmethod
    def _from_archive(cls, arrays, meta):
        if not isinstance(meta, dict) or meta.get("schema") != cls._schema:
            invalid("path", "a contact comparison with the original schema")
        arrays = arrays.copy()
        ref = atom_axis(arrays.pop("reference_map"))
        var = atom_axis(arrays.pop("variant_map"))
        if ref.shape != var.shape or meta.get("units") != _UNITS:
            invalid("path", "paired original atom indices and model units")
        result = cls(
            **arrays,
            atom_map=dict(zip(ref.tolist(), var.tolist(), strict=True)),
            reference_metadata=meta.get("reference"),
            variant_metadata=meta.get("variant"),
            n_modes=meta.get("n_modes"),
            attribution=meta.get("attribution"),
        )
        result._check()
        return result


def _check_model(metadata, edges, weights):
    if (
        not isinstance(metadata, dict)
        or not isinstance(metadata.get("node_map"), dict)
        or metadata.get("type") not in tuple(cls.__name__ for cls in _MODELS)
        or metadata.get("units") != "normalized spring units"
        or metadata.get("boundary") != "isolated"
        or not isinstance(metadata.get("spring"), dict)
        or not isinstance(metadata.get("cutoff"), dict)
        or not isinstance(metadata.get("coordinate_digest_nm"), str)
        or "source_chemical_state_index" not in metadata
        or "source_frame" not in metadata
    ):
        invalid("path", "a recorded nonperiodic central-spring model")
    atoms = atom_axis(metadata["node_map"].get("atom_index"))
    check_graph(atoms, edges, weights)
    if metadata.get("graph_digest") != graph_digest(edges, weights):
        invalid("path", "the recorded weighted graph")
    return atoms


def _check_matrix(matrix, present):
    support = present[:, None] & present
    if (
        matrix.shape != support.shape
        or matrix.dtype.kind != "f"
        or not np.isfinite(matrix[support]).all()
        or np.any(matrix[support] < 0)
        or not np.isnan(matrix[~support]).all()
        or np.any(matrix.diagonal()[present] != 0)
        or not np.allclose(matrix, matrix.T, equal_nan=True, rtol=1e-12, atol=1e-14)
    ):
        invalid("path", "symmetric relative fluctuations on measured reporter pairs")


def _aligned_relative_fluctuations(window, positions, alignment):
    """Remove a least-squares rigid field on the specified ANM reference nodes."""
    from . import _rust
    from .torsion import _rigid_basis

    # Fit on the shared nodes, then evaluate on all reporters, including
    # reference-only reporters. The basis spans the union of both axes.
    union = np.union1d(alignment, positions)
    rigid, _, _ = _rigid_basis(window._coordinates()[union], np.ones(len(union)))
    fit = rigid[coordinates_axis(np.searchsorted(union, alignment), 3)]
    if np.linalg.matrix_rank(fit) != 6:
        invalid("alignment_nodes", "at least three noncollinear alignment nodes")
    factors, _ = window._spectral_factors()
    motion = np.linalg.pinv(fit) @ factors[coordinates_axis(alignment, 3)]
    basis = rigid[coordinates_axis(np.searchsorted(union, positions), 3)]
    residual = factors[coordinates_axis(positions, 3)] - basis @ motion
    traces = _rust.covariance_traces(residual, 3)
    diagonal = traces.diagonal()
    return np.maximum(0, diagonal[:, None] + diagonal - 2 * traces)


class _Measurement(NamedTuple):
    """Native graph and observable for one mode window on a fixed reporter axis."""

    edges: np.ndarray
    weights: np.ndarray
    values: np.ndarray
    metadata: dict
    methods: list


def _measure(model, positions, n_modes, budget, role, alignment):
    """Use a shallow copy to protect the caller's spectrum and attribution."""
    try:
        window = copy(model).solve_modes(n_modes, dense_memory_mib=budget)
        if alignment is None:
            values = window.get_relative_fluctuations(nodes=positions)
        else:
            values = _aligned_relative_fluctuations(window, positions, alignment)
    except (ArgumentError, DegenerateNetworkError, InvalidSpectrumError) as exc:
        exc.add_note(f"Contact comparison graph: {role}")
        raise
    edges = model.atom_indices[model._network.edges]
    weights = model._weights.copy()
    metadata = window._model_metadata()
    if alignment is not None:
        metadata["alignment_atoms"] = model.atom_indices[alignment].tolist()
    metadata["reporter_atoms"] = model.atom_indices[positions].tolist()
    metadata["graph_digest"] = graph_digest(edges, weights)
    return _Measurement(edges, weights, values, metadata, window._citations())


def _compare(
    reference,
    variant,
    atom_map,
    nodes,
    n_modes,
    budget,
    edits=None,
    *,
    alignment_nodes=None,
    reference_measurement=None,
):
    mapping = atom_correspondence(
        reference.atom_indices, variant.atom_indices, atom_map
    )
    axis = reference._axis(nodes)
    atoms = reference.atom_indices[axis]
    index = {atom: i for i, atom in enumerate(variant.atom_indices)}
    other = np.asarray([index.get(mapping.get(i), -1) for i in atoms])
    present = other >= 0
    if present.sum() < 2:
        invalid("nodes", "at least two reporters with mapped variant atoms")
    alignment = other_alignment = None
    if alignment_nodes is not None:
        alignment = reference._axis(alignment_nodes, "alignment_nodes")
        mapped = [mapping.get(i) for i in reference.atom_indices[alignment]]
        if reference._components != 3 or len(mapped) < 3 or None in mapped:
            invalid("alignment_nodes", "at least three mapped nodes of an ANM")
        other_alignment = np.asarray([index[atom] for atom in mapped])
    with _without_tracking():
        if reference_measurement is None:
            reference_measurement = _measure(
                reference, axis, n_modes, budget, "reference", alignment
            )
        edges, weights, original, meta, first = reference_measurement
        other_edges, other_weights, values, other_meta, second = _measure(
            variant, other[present], n_modes, budget, "variant", other_alignment
        )
    updated = np.full_like(original, np.nan)
    updated[np.ix_(present, present)] = values
    if edits is not None:
        other_meta["contact_overrides"] = [[i, j, w] for (i, j), w in edits.items()]
    operation = "compare_contact_changes" if edits is None else "perturb_contacts"
    methods = [*first, *second, f"molsysmt:{msm.__version__}"]
    result = ContactChangeComparison(
        atoms,
        mapping,
        edges,
        weights,
        other_edges,
        other_weights,
        original,
        updated,
        meta,
        other_meta,
        n_modes,
        record(operation, methods),
    )
    return result, methods


@signal(tags=["enm", "contacts", "comparison"])
@arg_digest()
def compare_contact_changes(
    reference,
    variant,
    *,
    atom_map=None,
    nodes=None,
    alignment_nodes=None,
    n_modes="all",
    dense_memory_mib=256,
    skip_digestion=False,
):
    """Compare two prepared contact graphs and their relative fluctuations.

    Both models retain their complete native networks in the calculation.
    An edge incident to an unmapped atom is reported separately. Only
    pairs of mapped atoms contribute to gains, losses and weight changes.

    Parameters
    ----------
    reference, variant : GaussianNetworkModel or AnisotropicNetworkModel
        Nonperiodic central-spring models of the same family. Coordinates,
        cutoffs and spring laws may differ. Check comparable weight scales.
    atom_map : dict, optional
        One-to-one mapping from original reference atom indices to original
        variant atom indices. Omission asserts identical indexing and
        requires identical atom sets.
    nodes : str, list of int or numpy.ndarray, optional
        Report fluctuations among these reference model positions or a
        MolSysMT selection. Default is all reference nodes. At least two
        must map to the variant. Edge accounting always covers both graphs.
    alignment_nodes : str, list of int or numpy.ndarray, optional
        For ANM, remove the best fitting infinitesimal rigid motion on
        these reference model positions and their variant counterparts.
        Use at least three mapped noncollinear nodes. By default each
        model uses its own whole-network rigid reference.
    n_modes : int or "all", default="all"
        Positive mode count used independently on each graph.
    dense_memory_mib : float, default=256
        Dense workspace budget for each mode solver. The two output
        matrices additionally scale quadratically with reporter count.
    skip_digestion : bool, default=False
        Reserved for internal use.

    Returns
    -------
    ContactChangeComparison
        Edge counts and dimensionless weights, relative fluctuations in
        inverse model spring units, atom correspondence and attribution.

    Raises
    ------
    elastnetmt.ArgumentError
        Invalid model, map, reporter selection or spectral settings.
    elastnetmt.DegenerateNetworkError
        A graph has unconstrained motions.
    elastnetmt.InvalidSpectrumError
        The requested spectrum cannot be certified.

    Examples
    --------
    For two models with shared atom indexing, reproduce the comparable
    spring changes on the reference geometry.

    .. code-block:: python

        comparison = enm.compare_contact_changes(original, modified)
        print(comparison.summary())
        fixed = enm.perturb_contacts(original, comparison.changes)
    """
    _model(reference, "reference")
    _model(variant, "variant")
    if type(reference) is not type(variant):
        invalid("variant", "the same model family as the reference")
    result, _ = _compare(
        reference,
        variant,
        atom_map,
        nodes,
        n_modes,
        dense_memory_mib,
        alignment_nodes=alignment_nodes,
    )
    return result


@signal(tags=["enm", "contacts", "perturbation"])
@arg_digest()
def perturb_contacts(
    model,
    changes,
    *,
    nodes=None,
    alignment_nodes=None,
    n_modes="all",
    dense_memory_mib=256,
    skip_digestion=False,
):
    """Set individual spring weights and measure the effect at fixed geometry.

    Parameters
    ----------
    model : GaussianNetworkModel or AnisotropicNetworkModel
        Prepared nonperiodic central-spring network. The input is unchanged.
    changes : dict
        Undirected pairs of original atom indices mapped to absolute
        dimensionless weights. Zero removes an existing contact. A positive
        value sets or adds a spring, including outside the preparation
        cutoff. An empty dictionary is an unchanged-network control.
    nodes : str, list of int or numpy.ndarray, optional
        Reference model positions or MolSysMT selection for the relative
        fluctuation matrices. Defaults to all nodes.
    alignment_nodes : str, list of int or numpy.ndarray, optional
        In ANM remove the rigid motion fitted on these model positions
        or this MolSysMT selection, as in ``compare_contact_changes``.
    n_modes : int or "all", default="all"
        Positive mode count used independently on each graph.
    dense_memory_mib : float, default=256
        Dense workspace budget per mode solver, excluding output matrices.
    skip_digestion : bool, default=False
        Reserved for internal use.

    Returns
    -------
    ContactChangeComparison
        The same result as ``compare_contact_changes``, with the requested
        overrides in ``variant_metadata["contact_overrides"]``.

    Raises
    ------
    elastnetmt.ArgumentError
        Invalid contact, weight, model or spectral setting.
    elastnetmt.DegenerateNetworkError
        The original or modified network has unconstrained motions.
    elastnetmt.InvalidSpectrumError
        The requested spectrum cannot be certified.

    Examples
    --------
    Set one spring between original atoms 8 and 15 to weight 0.5.

    .. code-block:: python

        result = enm.perturb_contacts(model, {(8, 15): 0.5})
        print(result.summary(), result.delta)
    """
    _model(model, "model")
    edits = _overrides(changes, model.atom_indices)
    variant = _edited_network(model, edits)
    result, _ = _compare(
        model,
        variant,
        None,
        nodes,
        n_modes,
        dense_memory_mib,
        edits,
        alignment_nodes=alignment_nodes,
    )
    return result
