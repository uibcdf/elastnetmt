"""Quasi-rigid domain partitions from longitudinal distance fluctuations."""

from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from scipy.cluster.vq import ClusterError, kmeans2
from scipy.sparse import coo_matrix, csgraph
from scipy.sparse.linalg import ArpackNoConvergence, eigsh
from smonitor import signal

from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import integer, invalid
from ._private.contacts import get_contacts
from ._private.network_analysis import coordinate_digest, write_result_archive
from ._pyunitwizard import puw
from .directional import _axes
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
    scale = float(np.sqrt(variances).mean()) if len(pairs) else 0.0
    weights = (
        np.exp(-0.5 * (np.sqrt(variances) / scale) ** 2)
        if scale
        else np.ones(len(pairs))
    )
    left, right = pairs.T
    adjacency = coo_matrix(
        (
            np.concatenate((weights, weights)),
            (np.concatenate((left, right)), np.concatenate((right, left))),
        ),
        shape=(model.n_nodes, model.n_nodes),
    ).tocsr()
    adjacency.eliminate_zeros()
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
            if isinstance(prepared.cutoff, str)
            else {
                "value": float(puw.get_value(prepared.cutoff, to_unit="nm")),
                "unit": "nm",
            },
            "scale": scale,
            "n_modes": factors.shape[1],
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
