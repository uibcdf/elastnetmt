"""Finite block motions reconstructed from Cartesian RTB tangents."""

import molsysmt as msm
import numpy as np
from scipy.spatial.transform import Rotation

from .._pyunitwizard import puw
from .arguments import invalid


def output_blocks(molecular_system, node_atoms, atoms, blocks):
    """Associate modeled atoms and unambiguous groups with their rigid blocks."""
    block_for_node = {
        int(node_atoms[node]): index
        for index, axis in enumerate(blocks)
        for node in axis
    }
    labels = msm.get(molecular_system, element="atom", group_index=True)
    groups = {}
    if labels is not None:
        for atom, block in block_for_node.items():
            label = labels[atom]
            if isinstance(label, (int, np.integer)) and label >= 0:
                groups.setdefault(int(label), set()).add(block)
    memberships = [[] for _ in blocks]
    for position, atom in enumerate(atoms):
        block = block_for_node.get(int(atom))
        if block is None:
            label = None if labels is None else labels[atom]
            options = (
                groups.get(int(label), ())
                if isinstance(label, (int, np.integer))
                else ()
            )
            if not options:
                continue
            if len(options) != 1:
                invalid(
                    "output_selection",
                    "an unambiguous rigid block for each extended group",
                )
            block = next(iter(options))
        memberships[block].append(position)
    return tuple(np.asarray(axis, dtype=int) for axis in memberships)


def rigid_coordinates(
    reference, anchors, directions, coefficients, blocks, target_blocks
):
    """Exponentiate the minimum-norm block rotation in the reference axes."""
    result = np.broadcast_to(reference, (len(coefficients), *reference.shape)).copy()
    for block, selected in zip(blocks, target_blocks, strict=True):
        points = anchors[block]
        center = points.mean(axis=0)
        local = points - center
        tangent = directions[:, block, :]
        translation = tangent.mean(axis=1)
        angular_modes = np.zeros((len(directions), 3))
        radius = np.linalg.norm(local, axis=1).max()
        if radius > 0:
            design = np.cross(np.eye(3)[:, None, :], local[None, :, :] / radius)
            design = design.reshape(3, -1).T
            inverse = np.linalg.pinv(
                design, rcond=max(design.shape) * np.finfo(float).eps
            )
            angular_modes = (
                (tangent - translation[:, None, :]).reshape(len(directions), -1)
                @ inverse.T
                / radius
            )
        angles = coefficients @ angular_modes
        shifts = coefficients @ translation
        if not np.isfinite(angles).all() or not np.isfinite(shifts).all():
            invalid("coefficients", "finite rigid-body rotations and translations")
        rotations = Rotation.from_rotvec(angles).as_matrix()
        coordinates = msm.structure.rotate(
            puw.quantity(result[:, selected], "nm"),
            rotation=rotations[:, None, :, :],
            rotation_center=puw.quantity(center, "nm"),
        )
        moved = msm.structure.translate(
            coordinates, translation=puw.quantity(shifts[:, None, :], "nm")
        )
        result[:, selected] = puw.get_value(moved, to_unit="nm")
    result[~np.any(coefficients, axis=1)] = reference
    return result
