"""Numerical interpolation of ENM displacements between MolSysMT atom sets."""

from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from depdigest import dep_digest

from .arguments import invalid

_RADIAL_ENGINE = "scipy_rbf_linear"
_RADIAL_SETTINGS = {"kernel": "linear", "degree": 1, "smoothing": 0.0}


@dep_digest("lindelint")
def interpolate_displacements(nodes, displacements, targets, engine):
    """Evaluate LinDelInt's interpolator on explicitly prepared coordinates."""
    from lindelint import Interpolator

    interpolator = Interpolator(nodes, displacements, engine=engine)
    return interpolator.do_your_thing(targets), interpolator.engine_type


def interpolate_radial_displacements(nodes, displacements, targets):
    """Fit the linear radial basis and affine tail to all columns together."""
    from scipy.interpolate import RBFInterpolator
    from scipy.spatial import cKDTree

    if not np.isfinite(nodes).all():
        invalid("reconstruction", "finite radial anchor coordinates")
    span = np.ptp(nodes, axis=0).max()
    if span == 0:
        invalid("reconstruction", "distinct radial anchor coordinates")
    if not np.isfinite(span):
        invalid("reconstruction", "radial anchor coordinates within numerical range")
    scaled = (nodes - nodes[0]) / span
    nearest = cKDTree(scaled).query(scaled, k=2)[0][:, 1]
    if np.any(nearest == 0):
        invalid("reconstruction", "distinct radial anchor coordinates")
    centered = scaled - scaled.mean(axis=0)
    if np.linalg.matrix_rank(centered) < 3:
        invalid("reconstruction", "radial anchors spanning three dimensions")
    # Near-coincident anchors make the zero-smoothing system sensitive to roundoff.
    if np.any(nearest < np.sqrt(np.finfo(float).eps)):
        invalid("reconstruction", "well-separated anchors for a stable radial fit")
    try:
        interpolator = RBFInterpolator(nodes, displacements, **_RADIAL_SETTINGS)
    except np.linalg.LinAlgError:
        invalid("reconstruction", "a nonsingular radial interpolation system")

    # Check the fit before the projection restores the exact prescribed anchors.
    recovered = interpolator(nodes)
    tolerance = 1e-9 * np.max(np.abs(displacements), axis=0)
    if not np.isfinite(recovered).all() or np.any(
        np.abs(recovered - displacements) > tolerance
    ):
        invalid("reconstruction", "a stable radial fit that reproduces its anchors")
    return interpolator(targets)


def radial_interpolation_settings(executed_engine):
    """Record the configuration only when a radial interpolation was executed."""
    if executed_engine != _RADIAL_ENGINE:
        return {}
    from scipy import __version__

    return {
        "interpolation_settings": {**_RADIAL_SETTINGS, "scipy_version": __version__}
    }


def check_interpolation_engine(reconstruction, engine):
    if reconstruction == "radial" and engine != "vectorized":
        invalid("interpolation_engine", "the default value with radial reconstruction")


@dep_digest("lindelint")
def _prepared_map_type():
    import lindelint

    return getattr(lindelint, "PreparedMap", None)


def _prepare_interpolation_map(nodes, targets, *, coordinate_unit):
    prepared_map = _prepared_map_type()
    if prepared_map is None:
        invalid("interpolation_cache", "a LinDelInt installation with PreparedMap")
    return prepared_map(nodes, targets, coordinate_unit=coordinate_unit)


def _matching_interpolation_map(previous, nodes, targets, *, coordinate_unit):
    if previous is not None and previous.matches_geometry(
        nodes, targets, coordinate_unit=coordinate_unit
    ):
        return previous
    return _prepare_interpolation_map(nodes, targets, coordinate_unit=coordinate_unit)


def interpolation_references(executed_engine):
    if executed_engine is None:
        return ()
    if executed_engine == _RADIAL_ENGINE:
        from scipy import __version__

        return ("radial_mode_interpolation", "modehunter", f"scipy:{__version__}")
    from lindelint import __version__

    return (f"lindelint:{__version__}",)


class ModeInterpolationCache:
    """Reuse LinDelInt maps across mode samples with the same ordered geometry.

    The caller can share an instance between sample_modes and traverse_modes.
    It keeps one map per group from the latest interpolated projection. A map
    is reused only if its atom axes, source and target coordinates and unit
    match. Create a new instance to keep maps for another reference geometry.

    With ``fallback=True``, an installed LinDelInt without PreparedMap uses
    ordinary vectorized interpolation. The result records the executed engine.
    """

    def __init__(self, *, fallback=False):
        self._fallback = fallback
        self._maps = {}


@dataclass(frozen=True)
class DisplacementProjection:
    """Copy assigned anchor values and interpolate the other atoms in each group."""

    anchor_nodes: np.ndarray
    anchor_targets: np.ndarray
    groups: tuple[tuple[np.ndarray, np.ndarray], ...]
    node_atoms: np.ndarray
    target_atoms: np.ndarray
    scope: str

    def apply(
        self,
        nodes,
        displacements,
        targets,
        engine,
        *,
        reconstruction="lindelint",
        interpolation_cache=None,
    ):
        """Project any number of value columns together."""
        projected = np.zeros((len(targets), displacements.shape[1]), dtype=float)
        projected[self.anchor_targets] = displacements[self.anchor_nodes]
        if not projected.shape[1] or not self.groups:
            return projected, None
        if (
            interpolation_cache is not None
            and interpolation_cache._fallback
            and _prepared_map_type() is None
        ):
            interpolation_cache = None
        previous_maps = (
            None if interpolation_cache is None else interpolation_cache._maps
        )
        prepared_maps = {}
        executed_engine = None
        for node_positions, target_positions in self.groups:
            source = nodes[node_positions]
            destination = targets[target_positions]
            fields = displacements[node_positions]
            if reconstruction == "radial":
                values = interpolate_radial_displacements(source, fields, destination)
                executed_engine = _RADIAL_ENGINE
            elif previous_maps is None:
                values, executed_engine = interpolate_displacements(
                    source, fields, destination, engine
                )
            else:
                key = (
                    self.scope,
                    tuple(self.node_atoms[node_positions]),
                    tuple(self.target_atoms[target_positions]),
                )
                prepared = _matching_interpolation_map(
                    previous_maps.get(key), source, destination, coordinate_unit="nm"
                )
                values = prepared.apply(fields)
                executed_engine = "prepared_map"
                prepared_maps[key] = prepared
            if not np.isfinite(values).all():
                invalid("interpolation", "finite projected values")
            projected[target_positions] = values
        if interpolation_cache is not None:
            interpolation_cache._maps = prepared_maps
        return projected, executed_engine

    def apply_cartesian(
        self,
        nodes,
        fields,
        targets,
        engine,
        *,
        reconstruction="lindelint",
        interpolation_cache=None,
    ):
        """Extend a batch of Cartesian fields in one interpolation."""
        count = len(fields)
        columns = fields.transpose(1, 0, 2).reshape(len(nodes), 3 * count)
        result, executed_engine = self.apply(
            nodes,
            columns,
            targets,
            engine,
            reconstruction=reconstruction,
            interpolation_cache=interpolation_cache,
        )
        return result.reshape(len(targets), count, 3).transpose(
            1, 0, 2
        ), executed_engine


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
    node_atoms = np.asarray(node_atoms)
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
    return DisplacementProjection(
        anchor_nodes, anchor_targets, groups, node_atoms, target_atoms, scope
    )
