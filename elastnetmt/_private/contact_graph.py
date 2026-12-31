"""Shared checks for comparisons on prepared ENM atom axes."""

from collections.abc import Mapping
from hashlib import sha256

import numpy as np

from .arguments import integer, invalid


def atom_correspondence(reference_atoms, variant_atoms, atom_map):
    """Check an explicit partial bijection or an assertion of identical indexing."""
    ref = set(reference_atoms.tolist())
    var = set(variant_atoms.tolist())
    if atom_map is None:
        if ref != var:
            invalid("atom_map", "explicit correspondence for different atom sets")
        return {atom: atom for atom in reference_atoms.tolist()}
    if not isinstance(atom_map, Mapping) or not atom_map:
        invalid("atom_map", "a nonempty mapping from reference to variant atoms")
    mapping = {
        integer(k, "atom_map"): integer(v, "atom_map") for k, v in atom_map.items()
    }
    if not mapping.keys() <= ref or not set(mapping.values()) <= var:
        invalid("atom_map", "original atom indices on the two node axes")
    if len(set(mapping.values())) != len(mapping):
        invalid("atom_map", "a one-to-one correspondence between atoms")
    return mapping


def graph_digest(edges, weights):
    """Bind reported edge identities and weights to the archived calculation."""
    digest = sha256(np.ascontiguousarray(edges, dtype="<i8"))
    digest.update(np.ascontiguousarray(weights, dtype="<f8"))
    return digest.hexdigest()


def check_graph(nodes, edges, weights):
    """Validate a solved graph with one positive weight per undirected edge."""
    if (
        edges.ndim != 2
        or edges.shape[1] != 2
        or edges.dtype.kind not in "iu"
        or weights.dtype.kind != "f"
        or weights.shape != (len(edges),)
        or not np.isfinite(weights).all()
        or np.any(weights <= 0)
        or not np.array_equal(np.unique(edges), np.sort(nodes))
        or np.any(edges[:, 0] == edges[:, 1])
        or len(np.unique(np.sort(edges, axis=1), axis=0)) != len(edges)
    ):
        invalid(
            "path", "unique prepared contacts and positive dimensionless spring weights"
        )
