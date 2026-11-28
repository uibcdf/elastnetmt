"""Numerical interpolation of ENM displacements between MolSysMT atom sets."""

from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from depdigest import dep_digest

from .arguments import invalid


@dep_digest("lindelint")
def interpolate_displacements(nodes, displacements, targets, engine):
    """Evaluate LinDelInt's interpolator on explicitly prepared coordinates."""
    from lindelint import Interpolator

    interpolator = Interpolator(nodes, displacements, engine=engine)
    return interpolator.do_your_thing(targets), interpolator.engine_type


def interpolation_references(executed_engine):
    if executed_engine is None:
        return ()
    from lindelint import __version__

    return (f"lindelint:{__version__}",)


@dataclass(frozen=True)
class DisplacementProjection:
    """Copy assigned anchor values and interpolate the other atoms in each group."""

    anchor_nodes: np.ndarray
    anchor_targets: np.ndarray
    groups: tuple[tuple[np.ndarray, np.ndarray], ...]

    def apply(self, nodes, displacements, targets, engine):
        """Project any number of value columns together."""
        projected = np.zeros((len(targets), displacements.shape[1]), dtype=float)
        projected[self.anchor_targets] = displacements[self.anchor_nodes]
        if not projected.shape[1]:
            return projected, None
        executed_engine = None
        for node_positions, target_positions in self.groups:
            values, executed_engine = interpolate_displacements(
                nodes[node_positions],
                displacements[node_positions],
                targets[target_positions],
                engine,
            )
            if not np.isfinite(values).all():
                invalid("interpolation", "finite projected values")
            projected[target_positions] = values
        return projected, executed_engine


def _group_labels(system, atoms, attribute, chemical_state):
    selected, inverse = np.unique(atoms, return_inverse=True)
    labels = msm.get(
        system,
        element="atom",
        selection=selected,
        chemical_state=chemical_state,
        **attribute,
    )
    if labels is None:
        return np.full(len(atoms), -1, dtype=int)
    return np.asarray(
        [
            int(label) if isinstance(label, (int, np.integer)) else -1
            for label in labels
        ],
        dtype=int,
    )[inverse]


def prepare_projection(
    system, node_atoms, target_atoms, scope, *, chemical_state="reference"
):
    """Resolve source and target groups through public MolSysMT atom indices."""
    target_atoms = np.asarray(target_atoms)
    node_positions = {atom: i for i, atom in enumerate(node_atoms)}
    copied = np.isin(target_atoms, node_atoms)
    anchor_targets = np.flatnonzero(copied)
    anchor_nodes = np.asarray(
        [node_positions[atom] for atom in target_atoms[copied]], dtype=int
    )
    query = np.flatnonzero(~copied)
    groups = ()
    if query.size and scope == "global":
        groups = ((np.arange(len(node_atoms)), query),)
    elif query.size:
        attribute = {"group_index" if scope == "residue" else f"{scope}_index": True}
        source_labels = _group_labels(system, node_atoms, attribute, chemical_state)
        target_labels = _group_labels(
            system, target_atoms[query], attribute, chemical_state
        )
        groups = tuple(
            (np.flatnonzero(source_labels == label), query[target_labels == label])
            for label in dict.fromkeys(target_labels)
            if label >= 0 and np.any(source_labels == label)
        )
    if scope == "residue" and groups:
        if any(len(nodes) != 1 for nodes, _ in groups):
            invalid("reconstruction", "one anchor per residue being extended")
        anchor_nodes = np.concatenate(
            [
                anchor_nodes,
                *(np.repeat(nodes, len(positions)) for nodes, positions in groups),
            ]
        )
        anchor_targets = np.concatenate(
            [anchor_targets, *(positions for _, positions in groups)]
        )
        groups = ()
    if any(len(nodes) < 4 for nodes, _ in groups):
        invalid(
            "interpolation_scope", "at least four 3D anchors in each interpolated group"
        )
    return DisplacementProjection(anchor_nodes, anchor_targets, groups)
