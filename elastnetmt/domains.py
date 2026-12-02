"""Quasi-rigid domain partitions from longitudinal distance fluctuations."""

from dataclasses import dataclass
from hashlib import sha256

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from scipy.cluster.vq import ClusterError, kmeans2
from scipy.sparse import coo_matrix, csgraph, csr_matrix, issparse, triu
from scipy.sparse.linalg import ArpackNoConvergence, eigsh
from smonitor import signal

from ._ackredit import record
from ._private.archive import NumericResultArchive, atom_axis, read_numeric_archive
from ._private.arguments import integer, invalid
from ._private.contacts import get_contacts
from ._private.network_analysis import (
    coordinate_digest,
    positions,
    write_result_archive,
)
from ._private.smonitor import InvalidSpectrumError
from ._pyunitwizard import puw
from .directional import _axes
from .torsion import _covalent_state
from .variants import rigid_blocks

_SCHEMA = "elastnetmt.dynamic_domains@1"
_FIELDS = ("atom_indices", "membership", "contact_pairs", "distance_variances")


@dataclass(frozen=True)
class DynamicDomains:
    """Partition and longitudinal variance on the original model axes."""

    atom_indices: np.ndarray
    membership: np.ndarray
    contact_pairs: np.ndarray
    distance_variances: np.ndarray
    parameters: dict
    attribution: dict

    @property
    def blocks(self):
        """Return a mapping on the model axis for RTB."""
        return {
            int(label): np.flatnonzero(self.membership == label)
            for label in np.unique(self.membership)
        }

    @property
    def interdomain_contacts(self):
        """Return the original atom pairs that cross domain boundaries."""
        left, right = self.contact_pairs.T
        return self.atom_indices[
            self.contact_pairs[self.membership[left] != self.membership[right]]
        ]

    @property
    def within_domain_variance(self):
        """Mean variance of contacts inside each domain, with NaN if empty."""
        left, right = self.contact_pairs.T
        same = self.membership[left] == self.membership[right]
        groups = self.membership[left[same]]
        size = len(self.blocks)
        counts = np.bincount(groups, minlength=size)
        totals = np.bincount(
            groups, weights=self.distance_variances[same], minlength=size
        )
        return np.divide(totals, counts, out=np.full(size, np.nan), where=counts > 0)

    def rigid_blocks(self, model):
        """Build a rigid-block ANM on the original reference geometry."""
        if (
            not np.array_equal(model.atom_indices, self.atom_indices)
            or coordinate_digest(model._coordinates())
            != self.parameters["coordinate_digest_nm"]
        ):
            invalid("model", "the ordered atom axis and geometry of the partition")
        return rigid_blocks(model, self.blocks)

    def agreement(self, other):
        """Fraction of atom pairs with the same co-membership in both partitions."""
        if not isinstance(other, DynamicDomains) or not np.array_equal(
            self.atom_indices, other.atom_indices
        ):
            invalid("other", "a partition on the same ordered atom axis")
        total = len(self.atom_indices) * (len(self.atom_indices) - 1) // 2
        if not total:
            return 1.0
        columns = np.column_stack((self.membership, other.membership))
        _, counts = np.unique(columns, axis=0, return_counts=True)
        disagreement = sum(
            int(np.dot(sizes, sizes - 1) // 2)
            for sizes in (np.bincount(columns[:, 0]), np.bincount(columns[:, 1]))
        ) - int(np.dot(counts, counts - 1))
        return 1.0 - disagreement / total

    def save(self, path):
        """Save the partition, affinity inputs, and attribution."""
        write_result_archive(
            path,
            {
                "schema": _SCHEMA,
                "variance_convention": "longitudinal normalized spring units",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _FIELDS},
        )

    @classmethod
    def load(cls, path):
        """Reopen mapped domains and validate the numeric axes."""
        arrays, metadata = read_numeric_archive(path, _SCHEMA, _FIELDS)
        size = len(atom_axis(arrays["atom_indices"], np.iinfo(np.int64).max))
        labels, pairs, variances = (arrays[name] for name in _FIELDS[1:])
        if (
            metadata.get("variance_convention")
            != "longitudinal normalized spring units"
            or not isinstance(metadata.get("parameters"), dict)
            or not isinstance(metadata.get("attribution"), dict)
            or labels.shape != (size,)
            or labels.dtype.kind not in "iu"
            or not np.array_equal(np.unique(labels), np.arange(len(np.unique(labels))))
            or pairs.ndim != 2
            or pairs.shape[1] != 2
            or pairs.dtype.kind not in "iu"
            or np.any((pairs < 0) | (pairs >= size))
            or np.any(pairs[:, 0] == pairs[:, 1])
            or variances.shape != (len(pairs),)
            or variances.dtype.kind != "f"
            or not np.isfinite(variances).all()
            or np.any(variances < 0)
        ):
            invalid("path", "a complete dynamic partition and finite contact variances")
        return cls(
            **arrays,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )


def _embedding(affinity, count, rng):
    from . import _rust

    size = affinity.shape[0]
    laplacian = csgraph.laplacian(affinity, normed=True).tocsr()
    if size <= 256 or count > size // 2:
        values, vectors = _rust.eigh(laplacian.toarray())
        return values[:count], vectors[:, :count]
    try:
        values, vectors = eigsh(
            laplacian, k=count, which="SM", v0=rng.normal(size=size)
        )
    except ArpackNoConvergence:
        invalid("n_domains", "a converged spectral embedding for this affinity graph")
    order = np.argsort(values)
    return values[order], vectors[:, order]


def _partition(affinity, groups, max_domains, seed):
    size = affinity.shape[0]
    if groups == 1 or size == 1:
        return np.zeros(size, dtype=int)
    if groups == size:
        return np.arange(size)
    rng = np.random.default_rng(seed)
    count = min(max_domains + 1, size) if groups == "auto" else groups
    values, vectors = _embedding(affinity, count, rng)
    if groups == "auto":
        gaps = np.diff(values)
        groups = (
            1 + np.flatnonzero(np.isclose(gaps, gaps.max(), rtol=1e-10, atol=1e-14))[0]
        )
        if groups == 1:
            return np.zeros(size, dtype=int)
        vectors = vectors[:, :groups]
    row_norm = np.linalg.norm(vectors, axis=1)
    if np.any(row_norm == 0):
        invalid("n_domains", "an embedding with a nonzero row per node")
    try:
        _, labels = kmeans2(
            vectors / row_norm[:, None],
            groups,
            minit="++",
            seed=rng,
            missing="raise",
            iter=50,
        )
    except ClusterError:
        invalid(
            "n_domains", "a partition with the requested number of nonempty domains"
        )
    _, first, inverse = np.unique(labels, return_index=True, return_inverse=True)
    return np.argsort(np.argsort(first))[inverse]


def _domain_distances(model, cutoff, n_modes):
    prepared = get_contacts(
        model.molecular_system, selection=model.atom_indices, cutoff=cutoff, pbc=False
    )
    order = {int(atom): index for index, atom in enumerate(model.atom_indices)}
    axis = np.asarray([order[int(atom)] for atom in prepared.atom_indices], dtype=int)
    pairs = axis[prepared.edges]
    factors, total_modes = model._spectral_factors(n_modes)
    variances = model._distance_fluctuations(pairs, n_modes, factors=factors)
    if not np.isfinite(variances).all():
        invalid("model", "finite contact distance fluctuations")
    return pairs, variances, prepared.cutoff, factors.shape[1], total_modes


def _affinity(size, pairs, deviations):
    scale = float(deviations.mean()) if len(pairs) else 0.0
    weights = np.exp(-0.5 * (deviations / scale) ** 2) if scale else np.ones(len(pairs))
    left, right = pairs.T
    adjacency = coo_matrix(
        (
            np.concatenate((weights, weights)),
            (np.concatenate((left, right)), np.concatenate((right, left))),
        ),
        shape=(size, size),
    ).tocsr()
    adjacency.eliminate_zeros()
    return adjacency, scale


@signal(tags=["enm", "domains"])
@arg_digest()
def dynamic_domains(
    model,
    n_domains="auto",
    *,
    cutoff="10 angstroms",
    n_modes="all",
    max_domains=10,
    seed=0,
    skip_digestion=False,
):
    """Partition an isolated ANM by distance fluctuations on nearby pairs.

    Pass one count for a connected graph or one count per connected
    component in first-node order. ``"auto"`` selects the largest normalized
    Laplacian eigengap up to ``max_domains`` in each connected component.
    The affinity uses mean-root fluctuation
    scaling as in SPECTRUS and longitudinal pair variances.
    """
    _axes(model, None, None)
    pairs, variances, cutoff, count_modes, total_modes = _domain_distances(
        model, cutoff, n_modes
    )
    adjacency, scale = _affinity(model.n_nodes, pairs, np.sqrt(variances))
    count, labels = csgraph.connected_components(adjacency, directed=False)
    automatic = isinstance(n_domains, str) and n_domains == "auto"
    max_domains = integer(max_domains, "max_domains", 1)
    requests = (
        ["auto"] * count
        if automatic
        else np.atleast_1d(np.asarray(n_domains, dtype=object))
    )
    if np.shape(requests) != (count,):
        invalid(
            "n_domains", f"one domain count per connected affinity component ({count})"
        )
    membership = np.empty(model.n_nodes, dtype=int)
    component_counts = []
    offset = 0
    for label, request in enumerate(requests):
        component = np.flatnonzero(labels == label)
        groups = "auto" if automatic else integer(request, "n_domains", 1)
        if not automatic and groups > len(component):
            invalid("n_domains", "at most as many domains as nodes in each component")
        local = _partition(
            adjacency[component][:, component], groups, max_domains, seed
        )
        membership[component] = offset + local
        component_counts.append(int(local.max() + 1))
        offset += component_counts[-1]
    return DynamicDomains(
        model.atom_indices.copy(),
        membership,
        pairs,
        variances,
        {
            "coordinate_digest_nm": coordinate_digest(model._coordinates()),
            "reference_structure_index": model._input_structure_index,
            "cutoff": "all"
            if isinstance(cutoff, str)
            else {
                "value": float(puw.get_value(cutoff, to_unit="nm")),
                "unit": "nm",
            },
            "scale": scale,
            "n_modes": count_modes,
            "total_modes": total_modes,
            "seed": seed,
            "n_components": count,
            "component_domain_counts": component_counts,
            "clustering": "normalized Laplacian and seeded k-means",
            "count_selection": "largest eigengap" if automatic else "fixed",
            "max_domains_per_component": max_domains if automatic else None,
            "geometry_only": scale == 0,
            "diagonal": 0,
        },
        model._credit("dynamic_domains", "spectrus", f"molsysmt:{msm.__version__}"),
    )


@dataclass(frozen=True)
class MechanicalBridgingScores(NumericResultArchive):
    """Change in inverse-positive spectral trace after removing nonbonded edges."""

    atom_indices: np.ndarray
    group_indices: np.ndarray
    perturbed_trace: np.ndarray
    zero_modes: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.mechanical_bridging@1"
    _units = {"normalized_laplacian_trace": "dimensionless"}

    @property
    def scores(self):
        return self.perturbed_trace - self.parameters["intact_trace"]

    @property
    def disconnects(self):
        return self.zero_modes > self.parameters["intact_zero_modes"]

    @property
    def connected_ranking(self):
        keep = np.flatnonzero(~self.disconnects)
        return self.group_indices[keep[np.argsort(-self.scores[keep], kind="stable")]]

    def minimum_shifted(self, *, remove_outliers=False, mad_multiplier=100.0):
        """Apply the optional ProDy-style MAD screen and minimum offset."""
        if not isinstance(remove_outliers, bool):
            invalid("remove_outliers", "a boolean")
        if (
            not isinstance(mad_multiplier, (int, float))
            or not np.isfinite(mad_multiplier)
            or mad_multiplier <= 0
        ):
            invalid("mad_multiplier", "a positive finite multiplier")
        values = np.where(self.disconnects, np.nan, self.perturbed_trace)
        finite = np.isfinite(values)
        if remove_outliers and finite.any():
            distance = np.abs(values - np.median(values[finite]))
            values[distance > mad_multiplier * np.median(distance[finite])] = np.nan
            finite = np.isfinite(values)
        if finite.any():
            values -= np.min(values[finite])
        return values

    def _check_archive(self):
        atom_axis(self.atom_indices, np.iinfo(np.int64).max)
        atom_axis(self.group_indices, np.iinfo(np.int64).max)
        count = len(self.atom_indices)
        base = self.parameters.get("intact_trace")
        zeros = self.parameters.get("intact_zero_modes")
        size = self.parameters.get("n_nodes")
        if (
            self.group_indices.shape != (count,)
            or self.perturbed_trace.shape != (count,)
            or (self.perturbed_trace < 0).any()
            or self.zero_modes.shape != (count,)
            or self.zero_modes.dtype.kind not in "iu"
            or not isinstance(base, (int, float))
            or not np.isfinite(base)
            or base < 0
            or type(size) is not int
            or type(zeros) is not int
            or not 1 <= zeros <= size
            or (self.zero_modes < zeros).any()
            or (self.zero_modes > size).any()
        ):
            invalid("path", "valid normalized Laplacian traces on the saved group axis")


def _ensemble_distances(model, target_system, structure_indices, atom_map, cutoff):
    try:
        mapped = [
            integer(atom_map[int(atom)], "atom_map") for atom in model.atom_indices
        ]
    except (KeyError, TypeError, IndexError):
        invalid("atom_map", "one observed atom for every model node")
    target_count = msm.get(target_system, n_atoms=True)
    if len(set(mapped)) != len(mapped) or max(mapped) >= target_count:
        invalid("atom_map", "distinct, in-range ensemble atom indices")
    if isinstance(structure_indices, str):
        indices = np.arange(msm.get(target_system, n_structures=True))
    else:
        indices = np.atleast_1d(structure_indices)
    if len(indices) < 2:
        invalid("structure_indices", "at least two observed structures")
    count = len(mapped)
    mean = np.zeros((count, count))
    sum_squares = np.zeros_like(mean)
    # Accumulate centered sums per block so memory stays bounded by block size.
    seen = 0
    for start in range(0, len(indices), 8):
        block = indices[start : start + 8]
        distances = msm.structure.get_distances(
            target_system,
            selection=mapped,
            structure_indices=block,
            pbc=False,
            parallel=False,
        )
        values = np.asarray(puw.get_value(distances, to_unit="nm"))
        block_mean = values.mean(axis=0)
        delta = block_mean - mean
        total = seen + len(block)
        sum_squares += np.square(values - block_mean).sum(axis=0) + np.square(delta) * (
            seen * len(block) / total
        )
        mean += delta * (len(block) / total)
        seen = total
    if not np.isfinite(mean).all() or not np.isfinite(sum_squares).all():
        invalid("target_system", "finite observed distances on the mapped atom axis")
    limit = (
        np.inf
        if isinstance(cutoff, str)
        else float(puw.get_value(cutoff, to_unit="nm"))
    )
    contacts = np.triu(mean <= limit, k=1)
    pairs = np.column_stack(np.nonzero(contacts))
    return pairs, np.sqrt(sum_squares[contacts] / seen), mapped, indices.tolist()


def _bridging_result(
    affinity, selected, atoms, groups, protected, modes, context, credit
):
    from . import _rust

    affinity.sort_indices()
    edges = triu(affinity, k=1, format="coo")
    pairs = np.column_stack((edges.row, edges.col)).astype(np.int64, copy=False)
    flags = np.fromiter(
        (tuple(sorted((groups[i], groups[j]))) in protected for i, j in pairs),
        dtype=np.uint8,
        count=len(pairs),
    )
    try:
        intact, zeros, traces, nullity = _rust.bridging_traces(
            len(groups),
            pairs,
            edges.data,
            flags,
            np.asarray(selected, dtype=np.int64),
            None if modes == "all" else modes,
        )
    except ValueError as exc:
        raise InvalidSpectrumError(
            extra={"model": "mechanical bridging", "reason": str(exc)}
        ) from exc
    digest = sha256(np.asarray(pairs, dtype="<i8").tobytes())
    digest.update(np.asarray(edges.data, dtype="<f8").tobytes())
    return MechanicalBridgingScores(
        atoms[selected],
        groups[selected],
        traces,
        nullity,
        {
            **context,
            "n_nodes": len(groups),
            "diagonal": 0,
            "affinity_sha256": digest.hexdigest(),
            "bridging_modes": modes,
            "intact_trace": intact,
            "intact_zero_modes": zeros,
            "retained_group_pairs": [
                list(map(int, pair)) for pair in sorted(protected)
            ],
            "solver": "Faer symmetric eigenvalues",
        },
        credit(),
    )


@signal(tags=["enm", "domains"])
@arg_digest()
def mechanical_bridging_scores_from_affinity(
    affinity,
    protected_pairs,
    nodes=None,
    *,
    bridging_modes="all",
):
    """Evaluate Eq. 4 on a prepared dense or sparse symmetric affinity graph.

    Rows and columns are original graph-node positions. Provide the protected
    pairs on that axis, including any covalent links to preserve. The diagonal
    is zero. A selected perturbation removes every unprotected incident edge
    before recomputing the normalized Laplacian. The nodes argument selects
    which perturbations to evaluate on the supplied graph. The result records node
    positions in both index arrays for compatibility with the molecular result.
    """
    if not issparse(affinity):
        affinity = np.asarray(affinity)
    if (
        len(affinity.shape) != 2
        or affinity.shape[0] != affinity.shape[1]
        or affinity.shape[0] == 0
        or affinity.dtype.kind not in "iuf"
    ):
        invalid("affinity", "a nonempty square numeric graph")
    size = affinity.shape[0]
    matrix = csr_matrix(affinity, dtype=float, copy=True)
    matrix.sum_duplicates()
    if (
        not np.isfinite(matrix.data).all()
        or np.any(matrix.data < 0)
        or np.any(matrix.diagonal() != 0)
    ):
        invalid("affinity", "finite nonnegative weights with a zero diagonal")
    diff = matrix - matrix.T
    if diff.nnz and np.max(np.abs(diff.data)) > 1e-12 * np.max(matrix.data):
        invalid("affinity", "symmetric weights on the original node axis")
    matrix = (0.5 * matrix + 0.5 * matrix.T).tocsr()
    matrix.eliminate_zeros()
    protected_pairs = np.asarray(protected_pairs)
    if protected_pairs.size and (
        protected_pairs.ndim != 2
        or protected_pairs.shape[1] != 2
        or protected_pairs.dtype.kind not in "iu"
        or np.any(protected_pairs < 0)
        or np.any(protected_pairs >= size)
        or np.any(protected_pairs[:, 0] == protected_pairs[:, 1])
    ):
        invalid(
            "protected_pairs", "a list of distinct-endpoint pairs on the affinity axis"
        )
    protected = {
        tuple(sorted(map(int, pair))) for pair in protected_pairs.reshape(-1, 2)
    }
    axis = np.arange(size, dtype=np.int64)
    selected = axis if nodes is None else positions(nodes, "nodes")
    if (
        not isinstance(selected, np.ndarray)
        or not len(selected)
        or np.any(selected < 0)
        or np.any(selected >= size)
        or len(np.unique(selected)) != len(selected)
    ):
        invalid("nodes", "distinct positions on the affinity axis")
    return _bridging_result(
        matrix,
        selected,
        axis,
        axis,
        protected,
        bridging_modes,
        {"affinity": "prepared affinity", "axis": "graph_node"},
        lambda: record(
            "mechanical_bridging_scores_from_affinity", ["mechanical_bridging"]
        ),
    )


@signal(tags=["enm", "domains"])
@arg_digest()
def mechanical_bridging_scores(
    model,
    nodes=None,
    *,
    cutoff="12 angstroms",
    n_modes="all",
    bridging_modes="all",
    target_system=None,
    atom_map=None,
    structure_indices="all",
):
    """Measure the mechanical bridging contribution of selected C-alpha nodes.

    The default graph derives from longitudinal ANM fluctuations. With an
    observed ensemble and reference-to-target atom map, use the ensemble's
    mean distances and distance standard deviations. Remove each selected
    node's nonbonded contacts while protecting assigned inter-residue bonds.
    Return full or truncated inverse spectral traces with disconnections
    marked by an increase in numerical nullity.
    """
    _axes(model, None, None)
    source = model.molecular_system
    labels = model.node_map()
    groups = np.asarray(labels["group_index"])
    if (
        not np.all(np.asarray(labels["atom_name"]) == "CA")
        or groups.dtype.kind not in "iu"
        or len(np.unique(groups)) != model.n_nodes
    ):
        invalid("model", "one C-alpha per modeled residue")
    state, bonds, _ = _covalent_state(source, legacy_single_state=True)
    full_groups = np.asarray(msm.get(source, element="atom", group_index=True))
    group_bonds = {
        tuple(sorted((full_groups[i], full_groups[j])))
        for i, j in bonds
        if full_groups[i] != full_groups[j]
    }
    if cutoff is None:
        invalid("cutoff", "all or a positive length defining affinity contacts")
    if target_system is None:
        pairs, variances, cutoff, n_used, _ = _domain_distances(model, cutoff, n_modes)
        deviations = np.sqrt(variances)
        context = {"affinity": "longitudinal ANM", "n_modes": n_used}
    else:
        pairs, deviations, mapped, indices = _ensemble_distances(
            model, target_system, structure_indices, atom_map, cutoff
        )
        context = {
            "affinity": "observed distance standard deviations",
            "target_atom_indices": mapped,
            "structure_indices": indices,
            "distance_unit": "nm",
        }
    affinity, scale = _affinity(model.n_nodes, pairs, deviations)
    return _bridging_result(
        affinity,
        model._axis(nodes),
        model.atom_indices,
        groups,
        group_bonds,
        bridging_modes,
        {
            **context,
            "structure_index": model._input_structure_index,
            "chemical_state_index": int(state),
            "coordinate_digest_nm": coordinate_digest(model._coordinates()),
            "sigma": scale,
            "cutoff": "all"
            if isinstance(cutoff, str)
            else {"value": float(puw.get_value(cutoff, to_unit="nm")), "unit": "nm"},
        },
        lambda: model._credit(
            "mechanical_bridging_scores",
            "spectrus",
            "mechanical_bridging",
            f"molsysmt:{msm.__version__}",
        ),
    )
