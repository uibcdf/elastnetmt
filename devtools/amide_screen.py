"""NH-R8. Rank signed ANM proposals for a finite local rotation check."""

import molsysmt as msm
import numpy as np

from elastnetmt import pyunitwizard as puw

from . import amide_direction as direction
from . import amide_linear as linear
from . import amide_orientation as axes

RULES = ("strain", "node", "bend", "vector", "rms", "peak", "end")
BUDGET = 0.05
THRESHOLD = 5.0  # degrees
MISSED_COST = 20


def flags(score):
    """Encode the upper 5% of a single structure and design, preserving ties."""
    score = np.round(np.asarray(score, dtype=float), 8)
    if not score.size or not np.isfinite(score).all() or np.any(score < 0):
        raise ValueError("Invalid NH-R8 priority")
    k = int(np.ceil(BUDGET * score.size))
    limit = np.partition(score.ravel(), -k)[-k]
    return np.where(score > limit, 2, score == limit).astype(np.uint8)


def probabilities(decision):
    """Read every 2, sample a common fraction of the 1s and skip every 0."""
    d = np.asarray(decision)
    if d.dtype.kind not in "iu" or np.any((d < 0) | (d > 2)):
        raise ValueError("Invalid inspection flags")
    left = BUDGET * d.size - np.count_nonzero(d == 2)
    tied = np.count_nonzero(d == 1)
    if not 0 < left <= tied + 1e-10:
        raise ValueError("Cutoff does not bracket the budget")
    return np.where(d == 1, min(1.0, left / tied), d == 2)


def local(system, triads):
    """Score changes relative to structure zero in each three-Cα probe."""
    triads = np.asarray(triads)
    pairs = triads[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2)
    edges = msm.structure.get_vectors(
        system,
        selection=pairs,
        pairs=True,
        output_type="dictionary",
        pbc=False,
        num_threads=1,
    )
    np.testing.assert_array_equal(edges["atom_indices"], pairs[:, 0])
    np.testing.assert_array_equal(edges["atom_indices_2"], pairs[:, 1])
    angle = msm.structure.get_angles(system, triplets=triads, pbc=False)
    angle = puw.get_value(angle, to_unit="degree")
    np.testing.assert_array_equal(edges["structure_indices"], np.arange(len(angle)))
    lengths = puw.get_value(edges["distances"], to_unit="angstrom").reshape(
        *angle.shape, 3
    )
    vectors = puw.get_value(edges["vectors"], to_unit="angstrom").reshape(
        *angle.shape, 3, 3
    )
    if (
        len(angle) < 2
        or not np.all(lengths > 0)
        or not np.isfinite(vectors).all()
        or not np.all((angle > 0) & (angle < 180))
    ):
        raise ValueError("Undefined local probe")
    strain = np.abs(lengths[1:] / lengths[0] - 1)
    change = np.linalg.norm(vectors[1:] - vectors[0], axis=-1) / lengths[0]
    return dict(
        strain=strain.max(axis=-1),
        bend=np.abs(angle[1:] - angle[0]),
        vector=change.max(axis=-1),
    )


def rank(xyz, moves, sites):
    """One starting network. Axes are design × mode × amplitude × sign × site."""
    shape = moves.shape[:-2]
    flat = moves.reshape(-1, *xyz.shape)
    system = axes.structures(np.concatenate([xyz[None], xyz + flat]))
    triads = sites[:, None] + np.arange(-1, 2)
    scores = {
        k: v.reshape(*shape, len(sites)) for k, v in local(system, triads).items()
    }
    lengths = np.linalg.norm(moves, axis=-1)
    rms = np.sqrt(np.mean(lengths**2, axis=-1))
    peak = lengths.max(axis=-1)
    scores.update(
        node=lengths[..., sites],
        rms=rms[..., None],
        peak=peak[..., None],
        end=(sites < 5) | (sites >= len(xyz) - 5),
    )
    decisions = {}
    for name in RULES:
        values = np.broadcast_to(scores[name], (*shape, len(sites)))
        decisions[name] = np.stack([flags(design) for design in values])
    return rms, peak, decisions


def controls():
    """Translation, rigid turn, uniform expansion and a 30° bend in the xy plane."""
    triad = np.array([[1.0, 0, 0], [0, 0, 0], [0, 1, 0]])
    h = np.sqrt(3) / 2
    turn = np.array([[0.5, h, 0], [-h, 0.5, 0], [0, 0, 1]])
    bent = triad.copy()
    bent[2] = [0.5, h, 0]
    xyz = np.stack([triad, triad + [2, -1, 3], triad @ turn, 1.25 * triad, bent])
    scores = local(axes.structures(xyz), [[0, 1, 2]])
    np.testing.assert_allclose(
        scores["strain"].ravel(), [0, 0, 0.25, 1 - 1 / np.sqrt(2)], atol=1e-10
    )
    np.testing.assert_allclose(scores["bend"].ravel(), [0, 0, 0, 30], atol=1e-10)
    np.testing.assert_allclose(scores["vector"][:3, 0], [0, 1, 0.25], atol=1e-10)
    finite, approx = linear.predict(
        triad[None], (xyz[1:] - triad)[:, None], triad[:1], [1.0]
    )
    gaps = direction.error(finite, approx).ravel()
    np.testing.assert_allclose(
        gaps[:3], [0, 60 - np.degrees(np.arctan(h)), 0], rtol=0, atol=direction.ATOL
    )
    return gaps
