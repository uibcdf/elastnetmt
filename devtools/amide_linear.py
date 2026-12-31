"""NH-R6. Compare finite and first-order transport of an explicit probe."""

import numpy as np

from . import amide_direction as direction
from . import amide_orientation as axes

FRACTIONS = (1.0, 0.5, 0.25, 0.125, 0.0625)
FITS = ("whole", "interior")


def tangent(q, d, u):
    """Apply the NH-R1 rotation derivative to target × site displacements.

    The initial triplets q are centred. q and d share the same length unit.
    The deposited unit probes u have shape (sites, 3).
    """
    if not all(np.isfinite(x).all() for x in (q, d, u)):
        raise ValueError("Nonfinite triplet input")
    np.testing.assert_allclose(np.linalg.norm(u, axis=-1), 1, atol=1e-10, rtol=0)
    moment = q.swapaxes(-1, -2) @ q
    inertia = np.trace(moment, axis1=-2, axis2=-1)[:, None, None] * np.eye(3) - moment
    if np.any(np.linalg.cond(inertia) > 1e8):
        raise ValueError("Degenerate amide triad")
    rhs = np.cross(q, d).sum(axis=-2)
    omega = np.linalg.solve(inertia, rhs[..., None])[..., 0]
    change = np.cross(omega, u)
    np.testing.assert_allclose((change * u).sum(axis=-1), 0, atol=1e-10, rtol=0)
    return change


def predict(initial, displacement, probes, fractions):
    """Return unit vectors on the fraction × target × site × xyz axes."""
    q = initial - initial.mean(axis=-2, keepdims=True)
    derivative = tangent(q, displacement, probes)
    scale = np.asarray(fractions)[:, None, None, None]
    linear = probes + scale * derivative
    linear /= np.linalg.norm(linear, axis=-1, keepdims=True)
    finite = np.empty_like(linear)
    for site, triad in enumerate(q):
        # One batched MolSysMT fit per site, with the initial triangle first.
        moves = scale * displacement[:, site]
        xyz = np.concatenate([triad[None], triad + moves.reshape(-1, 3, 3)])
        rotations = direction.rotations(axes.structures(xyz), np.arange(3), len(xyz))
        carried = rotations.transpose(0, 2, 1) @ probes[site]
        finite[:, :, site] = carried.reshape(len(fractions), len(displacement), 3)
    for estimate in (finite, linear):
        np.testing.assert_allclose(
            np.linalg.norm(estimate, axis=-1), 1, rtol=0, atol=1e-10
        )
    return finite, linear


def controls():
    """Check two paths with different analytic leading orders."""
    triad = np.array([[-1, 0, 0], [0, 1, 0], [1, 0, 0]], float)
    u = np.array([[1, 0, 0]], float)
    half = 0.5 ** np.arange(6)
    theta = np.radians(30) * half
    s = 0.5 * half
    c, b = np.cos(theta), np.sin(theta)
    rigid = np.tile(np.eye(3), (len(half), 1, 1))
    rigid[:, 0, 0] = rigid[:, 1, 1] = c
    rigid[:, 0, 1], rigid[:, 1, 0] = -b, b
    strain = np.eye(3) + s[:, None, None] * np.array([[1, -1, 0], [1, 0, 0], [0, 0, 0]])
    axis = np.array([1.0, -2, 3]) / np.sqrt(14.0)
    rotation = 2 * np.outer(axis, axis) - np.eye(3)
    checks = {}
    for name, maps, exact, approx, ratio in (
        ("rigid", rigid, theta, np.arctan(b), 8),
        ("deformed", strain, np.arctan2(s, 1 + 0.75 * s), np.arctan(s), 4),
    ):
        delta = triad @ maps.transpose(0, 2, 1) - triad
        finite, linear = predict(triad[None], delta[:, None], u, [1])
        moved = predict(
            (triad @ rotation.T + 7)[None],
            (delta @ rotation.T + [1, -4, 2])[:, None],
            u @ rotation.T,
            [1],
        )
        for v, transformed, angle in zip(
            (finite, linear), moved, (exact, approx), strict=True
        ):
            expected = np.stack(
                [np.cos(angle), np.sin(angle), np.zeros_like(angle)], axis=-1
            )
            np.testing.assert_allclose(v[0, :, 0], expected, rtol=0, atol=1e-10)
            np.testing.assert_allclose(transformed, v @ rotation.T, rtol=0, atol=1e-10)
        gap = direction.error(linear, finite).ravel()
        np.testing.assert_allclose(
            gap, np.degrees(abs(exact - approx)), rtol=0, atol=direction.ATOL
        )
        np.testing.assert_allclose(gap[-2] / gap[-1], ratio, rtol=0.05, atol=0)
        checks[name] = gap
    moved = np.broadcast_to([1.0, 2.0, -4.0], (1, 1, 3, 3))
    for prediction in predict(triad[None], moved, u, FRACTIONS):
        np.testing.assert_allclose(
            direction.error(prediction, u), 0, rtol=0, atol=direction.ATOL
        )
    return checks
