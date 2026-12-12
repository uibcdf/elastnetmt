from dataclasses import dataclass, replace

import molsysmt as msm
import numpy as np

from elastnetmt._private.arguments import invalid
from elastnetmt._pyunitwizard import puw


def validate_node_coordinates(coordinates, *, minimum_nodes=1):
    """Require distinct finite nodes of shape (N, 3) in explicit numeric units.

    Exact coincident nodes are invalid. Near coincidences retain their actual
    geometry; this operation does not impose a hidden physical distance cutoff.
    """
    values = np.asarray(coordinates, dtype=float)
    if values.ndim != 2 or values.shape[1] != 3 or not np.all(np.isfinite(values)):
        invalid("coordinates", "finite node coordinates of shape (N, 3)")
    if len(values) < minimum_nodes:
        invalid("selection", f"at least {minimum_nodes} network nodes")
    if len(np.unique(values, axis=0)) != len(values):
        invalid("coordinates", "distinct node positions without coincident nodes")
    return values


@dataclass
class PreparedNetwork:
    atom_indices: np.ndarray
    coordinates: np.ndarray
    edges: np.ndarray
    distances: np.ndarray
    cutoff: object
    periodic: bool
    edge_vectors: np.ndarray | None = None
    spring_context: object | None = None
    spring: object | None = None

    def subset(self, axis):
        """Return physical contacts on the ordered local axis and their source mask."""
        reindex = np.full(len(self.atom_indices), -1, dtype=np.int64)
        reindex[axis] = np.arange(len(axis))
        edges = reindex[self.edges]
        kept = (edges >= 0).all(axis=1)
        edges = edges[kept]
        flipped = edges[:, 0] > edges[:, 1]
        edges[flipped] = edges[flipped, ::-1]
        vectors = None
        if self.edge_vectors is not None:
            vectors = self.edge_vectors[kept]
            vectors[flipped] *= -1
        return replace(
            self,
            atom_indices=self.atom_indices[axis],
            coordinates=self.coordinates[axis],
            edges=edges,
            distances=self.distances[kept],
            edge_vectors=vectors,
        ), kept


def get_contacts(
    molecular_system,
    selection='atom_name=="CA"',
    structure_index=0,
    cutoff="12 angstroms",
    syntax="MolSysMT",
    minimum_nodes=1,
    pbc=True,
    directional=False,
):
    """Prepare one network on MolSysMT's public atom and structure axes."""
    atom_indices = np.array(
        msm.select(molecular_system, selection=selection, syntax=syntax), dtype=np.int64
    )
    if len(atom_indices) < minimum_nodes:
        invalid("selection", f"at least {minimum_nodes} network nodes")
    coordinates = msm.get(
        molecular_system,
        element="atom",
        selection=atom_indices,
        structure_indices=structure_index,
        coordinates=True,
    )
    coords = validate_node_coordinates(
        puw.get_value(coordinates[0], to_unit="nm"),
        minimum_nodes=minimum_nodes,
    ).copy()
    periodic = pbc and msm.pbc.has_pbc(molecular_system)
    n = len(coords)
    vectors = None
    if isinstance(cutoff, str) and cutoff == "all":
        i, j = np.triu_indices(n, k=1)
        edges = np.column_stack((i, j)).astype(np.int64, copy=False)
        vectors = pair_vectors(
            molecular_system,
            atom_indices[edges],
            coords[j] - coords[i],
            periodic=periodic,
            structure_index=structure_index,
        )
        distances = np.linalg.norm(vectors, axis=1)
    else:
        cutoff = puw.standardize(
            puw.quantity(cutoff) if isinstance(cutoff, str) else cutoff
        )
        offsets, targets, distances = msm.structure.get_neighbors(
            molecular_system,
            selection=atom_indices,
            structure_indices=structure_index,
            threshold=cutoff,
            output_type="csr",
            pbc=pbc,
        )
        i = np.repeat(np.arange(n, dtype=np.int64), np.diff(offsets))
        keep = i < targets
        edges = np.column_stack((i[keep], targets[keep])).astype(np.int64, copy=False)
        distances = np.asarray(puw.get_value(distances, to_unit="nm"))[keep]
    if np.any(~np.isfinite(distances)) or np.any(distances <= 0.0):
        invalid(
            "coordinates", "positive finite pair distances under the selected boundary"
        )
    if directional and vectors is None:
        i, j = edges.T
        vectors = pair_vectors(
            molecular_system,
            atom_indices[edges],
            coords[j] - coords[i],
            periodic=periodic,
            structure_index=structure_index,
        )
    return PreparedNetwork(
        atom_indices, coords, edges, distances, cutoff, periodic, vectors
    )


def pair_vectors(
    molecular_system, atom_pairs, differences, *, periodic, structure_index=0
):
    """Delegate periodic displacements to MolSysMT's public geometry."""
    if len(atom_pairs) == 0:
        return differences
    get_vectors = getattr(msm.structure, "get_vectors", None)
    if get_vectors is not None:
        # The network supplies a validated structure index and integer pairs.
        vectors = get_vectors(
            molecular_system,
            selection=atom_pairs,
            pairs=True,
            structure_indices=structure_index,
            pbc=periodic,
            skip_digestion=True,
        )
    elif periodic:
        return minimum_image_vectors(molecular_system, differences, structure_index)
    else:
        return differences
    return np.asarray(puw.get_value(vectors[0], to_unit="nm"), dtype=float)


def minimum_image_vectors(molecular_system, differences, structure_index=0):
    """Wrap prepared displacement vectors through MolSysMT's public API."""
    if len(differences) == 0:
        return differences
    from molsysmt.native import Structures

    box = msm.get(
        molecular_system,
        element="system",
        structure_indices=structure_index,
        box=True,
    )
    frame = Structures(coordinates=puw.quantity(differences[None], "nm"), box=box)
    wrapped = msm.pbc.wrap_to_mic(frame, compact=False)
    vectors = msm.get(wrapped, element="atom", coordinates=True)
    return np.asarray(puw.get_value(vectors[0], to_unit="nm"), dtype=float)
