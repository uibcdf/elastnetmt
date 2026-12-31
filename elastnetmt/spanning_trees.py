"""Weighted spanning trees of a connected Gaussian elastic network."""

from dataclasses import dataclass
from math import exp, fsum, log

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.archive import NumericResultArchive, atom_axis, numeric_digest
from ._private.arguments import invalid, tree_paths
from ._private.contact_graph import check_graph
from ._private.smonitor import InvalidSpectrumError
from ._private.tree_paths import bounded_paths, check_search
from .model import GaussianNetworkModel

_TOL = 1e-8


def _path_edges(paths, edges):
    """Index the active springs, independent of the direction along a path."""
    if paths is None:
        return []
    lookup = {tuple(sorted(pair)): i for i, pair in enumerate(edges)}
    result = []
    for path in paths:
        try:
            result.append(
                [
                    lookup[(min(a, b), max(a, b))]
                    for a, b in zip(path[:-1], path[1:], strict=True)
                ]
            )
        except KeyError:
            invalid(
                "paths", "consecutive nodes joined by an active spring in this model"
            )
    return result


def _spectral_error(reason):
    raise InvalidSpectrumError(extra={"model": "GNM spanning trees", "reason": reason})


def _marginals(factors, edges, weights):
    # Each row is sqrt(w_ij) times the difference of two covariance factors.
    # Bound the temporary storage even when the contact graph is dense.
    result = np.empty(len(edges))
    for first in range(0, len(edges), 256):
        block = slice(first, first + 256)
        i, j = edges[block].T
        rows = (factors[i] - factors[j]) * np.sqrt(weights[block, None])
        result[block] = np.einsum("ij,ij->i", rows, rows)
    if (
        not np.isfinite(result).all()
        or np.any(result <= 0)
        or np.any(result > 1 + _TOL)
        or not np.isclose(result.sum(), len(factors) - 1, rtol=_TOL, atol=0)
    ):
        _spectral_error("edge probabilities must lie in (0, 1] and sum to N - 1")
    return np.minimum(result, 1.0)


def _log_path_probability(factors, edges, weights, indices):
    # For path rows B, det(B B.T) = product(diag(R)**2) with B.T = QR.
    # Avoid squaring the condition number or forming an all-edge matrix.
    i, j = edges[indices].T
    rows = (factors[i] - factors[j]) * np.sqrt(weights[indices, None])
    try:
        diagonal = np.abs(np.linalg.qr(rows.T, mode="r").diagonal())
    except np.linalg.LinAlgError as error:
        _spectral_error(str(error))
    if np.any(diagonal <= 0) or not np.isfinite(diagonal).all():
        _spectral_error("singular transfer matrix for a simple path")
    value = 2 * fsum(np.log(diagonal))
    if value > _TOL:
        _spectral_error("path probability exceeds one")
    return min(0.0, value)


def _conditional_probabilities(logs):
    if not logs.size:
        return np.empty(0)
    with np.errstate(under="ignore"):
        scaled = np.exp(logs - logs.max())
        return scaled / scaled.sum()


def _entropy(probabilities):
    if not probabilities.size:
        return None
    positive = probabilities[probabilities > 0]
    return max(0.0, float(-np.dot(positive, np.log(positive))))


@dataclass(frozen=True)
class SpanningTreeStatistics(NumericResultArchive):
    """A weighted tree ensemble with optional queries between two nodes.

    Attributes
    ----------
    node_atoms : numpy.ndarray
        Original atom index of each model node.
    edge_nodes : numpy.ndarray
        Pairs of model node positions, one per active undirected spring.
    weights, edge_probabilities : numpy.ndarray
        Dimensionless input weights and marginal tree-inclusion probabilities
        on the same edge axis.
    log_partition : float
        Natural logarithm of the sum of products of weights over all trees.
    path_log_probabilities : numpy.ndarray
        Absolute log probabilities in the supplied path order.
    parameters, attribution : dict
        Original model, paths, units and method credits.
    """

    node_atoms: np.ndarray
    edge_nodes: np.ndarray
    weights: np.ndarray
    edge_probabilities: np.ndarray
    log_partition: float
    path_log_probabilities: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.spanning_tree_statistics@1"
    _units = {
        "weights": "dimensionless",
        "probability": "dimensionless",
        "entropy": "nat",
    }

    @property
    def structure_index(self):
        """Input structure on which the model was built."""
        return self.parameters["model"]["source_frame"]

    @property
    def cycle_rank(self):
        """Number of independent cycles in the active connected graph."""
        return len(self.weights) - len(self.node_atoms) + 1

    @property
    def edge_atoms(self):
        """Original atom indices of both endpoints of every active spring."""
        return self.node_atoms[self.edge_nodes]

    @property
    def tree_entropy(self):
        """Shannon entropy of the complete weighted tree distribution in nats."""
        terms = self.edge_probabilities * np.log(self.weights)
        return max(0.0, self.log_partition - fsum(terms))

    @property
    def path_atoms(self):
        """Ordered paths on the original atom axis."""
        return tuple(self.node_atoms[row] for row in self.parameters["paths"] or ())

    @property
    def path_nodes(self):
        """Ordered model positions for every route, including both endpoints."""
        return tuple(tuple(row) for row in self.parameters["paths"] or ())

    @property
    def path_search(self):
        """Automatic search settings, or None for explicit paths or no query."""
        return self.parameters.get("search")

    @property
    def path_probabilities(self):
        """Absolute probabilities of the supplied routes in the entire ensemble."""
        with np.errstate(under="ignore"):
            return np.exp(self.path_log_probabilities)

    @property
    def log_covered_probability(self):
        """Log coverage, minus infinity for an empty search, None without a query."""
        values = self.path_log_probabilities
        if not values.size:
            return None if self.path_search is None else -np.inf
        with np.errstate(under="ignore"):
            return min(0.0, float(np.logaddexp.reduce(values)))

    @property
    def covered_probability(self):
        """Coverage, zero for an empty search and None without a query."""
        if not self.path_log_probabilities.size:
            return None if self.path_search is None else 0.0
        return min(1.0, fsum(self.path_probabilities))

    @property
    def conditional_path_probabilities(self):
        """Route probabilities conditioned on the supplied set, in input order."""
        return _conditional_probabilities(self.path_log_probabilities)

    @property
    def conditional_path_entropy(self):
        """Shannon entropy in nats within the supplied paths, or None if absent."""
        return _entropy(self.conditional_path_probabilities)

    def _digest(self):
        metadata = {k: v for k, v in self.parameters.items() if k != "digest"}
        arrays = {f.name: getattr(self, f.name) for f in self._numeric_fields()}
        return numeric_digest([metadata, self.attribution], arrays)

    def _check_archive(self):
        try:
            unchanged = self.parameters.get("digest") == self._digest()
        except (TypeError, ValueError):
            unchanged = False
        if not unchanged:
            invalid("path", "unchanged tree statistics, graph, paths and credit")
        model = self.parameters.get("model")
        if (
            not isinstance(model, dict)
            or not isinstance(model.get("node_map"), dict)
            or type(model.get("source_frame")) is not int
            or model["source_frame"] < 0
            or model.get("spectrum") != "complete"
            or model.get("n_zero_modes") != 1
            or "paths" not in self.parameters
        ):
            invalid("path", "a complete molecular GNM, its source and path selection")
        atoms = atom_axis(self.node_atoms)
        check_graph(np.arange(len(atoms)), self.edge_nodes, self.weights)
        paths = tree_paths(self.parameters.get("paths"))
        _path_edges(paths, self.edge_nodes)
        if "search" in self.parameters:
            check_search(self.path_search, len(atoms), paths or ())
        p = self.edge_probabilities
        if (
            model["node_map"].get("atom_index") != atoms.tolist()
            or self.cycle_rank < 0
            or p.shape != self.weights.shape
            or np.any((p <= 0) | (p > 1))
            or not np.isclose(p.sum(), len(atoms) - 1, rtol=_TOL, atol=0)
            or self.path_log_probabilities.shape != (len(paths or ()),)
            or np.any(self.path_log_probabilities > 0)
            or fsum(self.path_probabilities) > 1 + _TOL
        ):
            invalid("path", "consistent GNM contacts, probabilities and path axes")

    def save(self, path):
        """Write a validated snapshot with the original graph and method credit."""
        self._check_archive()
        super().save(path)


@signal(tags=["enm", "gnm", "communication"])
@arg_digest()
def spanning_tree_statistics(model, *, paths=None):
    """Measure contact and path probabilities in a weighted GNM tree ensemble.

    Parameters
    ----------
    model : GaussianNetworkModel
        Connected molecular GNM. Each tree has weight equal to the product
        of its positive dimensionless spring weights. All positive modes
        enter the calculation, even if a low-mode query was run earlier.
    paths : list, tuple or numpy.ndarray, optional
        Distinct simple paths given by zero-based model node positions.
        Paths must share the same ordered endpoints and follow active
        contacts. Omit this argument for network and edge statistics only.

    Returns
    -------
    SpanningTreeStatistics
        Natural log partition, entropy, marginal contact probabilities and
        optional path probabilities. For automatic queries use
        `find_spanning_tree_paths`.

    Notes
    -----
    The matrix-tree theorem gives the partition from the complete spectrum.
    Transfer-current determinants give joint edge inclusion. Distinct simple
    paths between the same endpoints are mutually exclusive in a tree.
    Probabilities refer to graph connectivity. Thermodynamic populations
    and kinetic rates require independent physical evidence.
    """
    if not isinstance(model, GaussianNetworkModel):
        invalid("model", "a molecular GaussianNetworkModel")
    return _statistics(model, paths)


@signal(tags=["enm", "gnm", "communication"])
@arg_digest()
def find_spanning_tree_paths(
    model, source_node, target_node, *, max_path_nodes, nodes=None, max_paths=10000
):
    """Find and score every simple GNM route up to a specified node count.

    Parameters
    ----------
    model : GaussianNetworkModel
        Connected molecular network. The complete network determines all
        probabilities, including springs outside the search selection.
    source_node, target_node : int
        Distinct zero-based model positions, both in the search selection.
    max_path_nodes : int
        Maximum number of nodes per path including both endpoints. A direct
        contact uses two. This bound applies before comparing probabilities.
    nodes : str, list or numpy.ndarray, optional
        Eligible model positions or a MolSysMT selection. Default is all nodes.
    max_paths : int, default=10000
        Abort before scoring if more paths qualify. No partial set is returned.

    Returns
    -------
    SpanningTreeStatistics
        Paths ordered by node count then lexicographically by model position.
        An empty search has zero coverage and undefined conditional entropy.

    Raises
    ------
    elastnetmt.ArgumentError
        Invalid model, bounds, selection, endpoints or insufficient path budget.
    elastnetmt.DegenerateNetworkError
        The full network is disconnected.
    """
    if not isinstance(model, GaussianNetworkModel):
        invalid("model", "a molecular GaussianNetworkModel")
    search = dict(
        source_node=source_node,
        target_node=target_node,
        max_path_nodes=max_path_nodes,
        nodes=sorted(model._axis(nodes).tolist()),
        max_paths=max_paths,
    )
    paths = bounded_paths(search, model.n_nodes, model._network.edges)
    return _statistics(model, paths or None, search)


def _statistics(model, paths, search=None):
    edges = model._network.edges.copy()
    weights = model._weights.copy()
    queries = _path_edges(paths, edges)
    factors, _ = model._spectral_factors()
    values = model.get_eigenvalues()[1:]
    log_partition = fsum(np.log(values)) - log(model.n_nodes)
    p = _marginals(factors, edges, weights)
    logs = np.array(
        [_log_path_probability(factors, edges, weights, query) for query in queries]
    )
    if fsum(map(exp, logs)) > 1 + _TOL:
        _spectral_error("distinct path probabilities sum to more than one")
    if log_partition - fsum(p * np.log(weights)) < -_TOL:
        _spectral_error("negative spanning-tree entropy")
    methods = ["matrix_tree", "transfer_current", "tree_ensemble"]
    if queries:
        methods.append("tree_paths")
    parameters = {"model": model._model_metadata(), "paths": paths}
    operation = "spanning_tree_statistics"
    if search is not None:
        parameters["search"] = search
        operation = "find_spanning_tree_paths"
    result = SpanningTreeStatistics(
        model.atom_indices.copy(),
        edges,
        weights,
        p,
        log_partition,
        logs,
        parameters,
        model._credit(operation, *methods),
    )
    parameters["digest"] = result._digest()
    return result
