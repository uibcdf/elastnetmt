"""NH-R4. Express local ANM rotations in the axes of a specified node set."""

import molsysmt as msm
import numpy as np
from molsysmt.native import Structures

from elastnetmt import pyunitwizard as puw

from . import amide_order as nh
from . import interface_resolution as ir


def references(degree):
    """Select fitting nodes on the full network, independent of site coverage."""
    n = len(degree)
    trim = (n + 9) // 10
    return dict(
        whole=np.arange(n),
        interior=np.arange(trim, n - trim),
        packed=np.flatnonzero(degree >= np.median(degree)),
    )


def relative(basis, modes, nodes):
    """Subtract one fitted rigid displacement per mode, also outside the fit."""
    nodes = np.asarray(nodes)
    if (
        nodes.ndim != 1
        or nodes.dtype.kind not in "iu"
        or len(nodes) < 3
        or np.any(nodes < 0)
        or np.any(nodes >= len(basis) // 3)
        or len(np.unique(nodes)) != len(nodes)
    ):
        raise ValueError("Invalid orientation reference")
    axes = (3 * nodes[:, None] + np.arange(3)).ravel()
    coefficients, _, rank, _ = np.linalg.lstsq(basis[axes], modes[axes], rcond=None)
    if rank != 6:
        raise ValueError("Undefined reference rotation")
    return modes - basis @ coefficients


def angular(rec, modes):
    axes = 3 * rec.indices[:, None] + np.arange(-3, 6)
    return rec.derivatives @ modes[axes]


def measure(rec, network, fits, *, detail=False, check_covariance=False):
    """One spectrum, multiple references. All site axes precede NMR masking."""
    h = network.get_force_constant_matrix()
    basis = ir.rigid_basis(rec.xyz, 3)
    np.testing.assert_allclose(h @ basis, 0, atol=ir.ATOL, rtol=0)
    values, vectors = np.linalg.eigh(h)
    if max(abs(values[:6])) > ir.ATOL or values[6] <= ir.ATOL:
        raise ValueError("Unresolved internal spectrum")
    eig, modes = values[6:], vectors[:, 6:]
    first = np.isclose(eig, eig[0], atol=1e-10, rtol=1e-8)
    row = dict(
        nullity=6,
        lowest=float(eig[0]),
        highest=float(eig[-1]),
        condition=float(eig[-1] / eig[0]),
        first_count=int(first.sum()),
        fits={},
    )
    if detail:
        row["stiffness"] = eig.tolist()
    if check_covariance:
        cov = (modes / eig) @ modes.T
    for name, nodes in fits.items():
        rotated = relative(basis, modes, nodes)
        parts = np.sum(angular(rec, rotated) ** 2, axis=1) / eig
        total = parts.sum(axis=1)
        if name == "whole":
            absolute = (np.sum(angular(rec, modes) ** 2, axis=1) / eig).sum(axis=1)
            np.testing.assert_allclose(total, absolute, atol=ir.ATOL, rtol=1e-6)
        if check_covariance:
            p = relative(basis, np.eye(len(h)), nodes)
            direct = rec.amplitudes(p @ cov @ p.T)
            np.testing.assert_allclose(total, direct, atol=1e-10, rtol=1e-9)
        fit = dict(
            nodes=nodes.tolist(),
            variance=total.tolist(),
            first=parts[:, first].sum(axis=1).tolist(),
        )
        if detail:
            fit["sum_over_sites_by_mode"] = parts.sum(axis=0).tolist()
        row["fits"][name] = fit
    return row


# Inversion symmetry gives equal rotational leverage to both halves.
LEFT = np.array(
    [[-3.1, 1.2, 0.3], [-2.2, -1.4, 0.7], [-1.5, 0.8, -1.1], [-1.1, 0.2, 1.4]]
)
CENTRE = np.vstack([LEFT, -LEFT])
STEP = 1e-5


def structures(xyz):
    return Structures(coordinates=puw.quantity(xyz, "angstrom"))


def probes(xyz, rotation):
    """Two schematic N–H vectors parallel to the original x axis."""
    indices = np.array([1, 5])
    derivatives = []
    for i in indices:
        nitrogen = xyz[i] + rotation @ [1, 1, 0]
        carbon = nitrogen + rotation @ [-1, 1, 0]
        derivatives.append(nh.jacobian(xyz[i - 1 : i + 2], nitrogen, carbon))
    empty = np.array([], dtype=int)
    return nh.Receptor(
        structures(xyz[None]),
        np.arange(len(xyz)),
        xyz,
        indices,
        np.array(derivatives),
        empty,
        empty,
        {},
    )


def rigid_controls(rotation, shift):
    """Compare signed derivatives with known fields and finite MolSysMT fits."""
    rec = probes(CENTRE @ rotation.T + shift, rotation)
    basis = ir.rigid_basis(rec.xyz, 3)
    spin = np.cross([0, 0, 1], CENTRE)
    hinge = spin.copy()
    hinge[:4] = 0
    fields = np.stack([np.ones_like(spin), spin, hinge, np.sin(CENTRE)]) @ rotation.T
    modes = fields.reshape(len(fields), -1).T
    offsets = np.stack([fields, -fields], axis=1).reshape(-1, len(CENTRE), 3)
    series = structures(np.concatenate([rec.xyz[None], rec.xyz + STEP * offsets]))

    def fit(nodes):
        result = msm.structure.least_rmsd_fit(
            series,
            selection_fit=nodes.tolist(),
            structure_indices=list(range(1, len(offsets) + 1)),
            reference_structure_index=0,
            use_gpu=False,
            num_threads=1,
            return_report=True,
        )
        return np.array([t["rotation"] for t in result["report"]["transforms"]])

    # MolSysMT maps each displaced structure back to structure zero.
    carried = np.stack(
        [
            fit(i + np.arange(-1, 2)).transpose(0, 2, 1) @ rotation[:, 0]
            for i in rec.indices
        ]
    )
    checks = {}
    for name, nodes, expected in (
        ("absolute", None, [0, 1]),
        ("left", np.arange(4), [0, 1]),
        ("right", np.arange(4, 8), [-1, 0]),
        ("whole", np.arange(8), [-0.5, 0.5]),
    ):
        v = modes if nodes is None else relative(basis, modes, nodes)
        response = angular(rec, v).transpose(0, 2, 1)
        signed = np.array([[0, float(nodes is None), s] for s in expected])
        analytic = signed[:, :, None] * rotation[:, 1]
        np.testing.assert_allclose(response[:, :3], analytic, atol=1e-10, rtol=0)
        aligned = (
            carried if nodes is None else np.einsum("tij,ktj->kti", fit(nodes), carried)
        )
        finite = (aligned[:, ::2] - aligned[:, 1::2]) / (2 * STEP)
        np.testing.assert_allclose(response, finite, atol=1e-7, rtol=0)
        checks[name] = dict(
            hinge=(response[:, 2] @ rotation[:, 1]).tolist(),
            analytic_error=float(np.max(abs(response[:, :3] - analytic))),
            finite_error=float(np.max(abs(response - finite))),
        )
    return checks


def terminal(length, strength):
    """Eight unchanged central nodes. Adjust only a synthetic extension."""
    layers = [-LEFT + [3.4 * k, 0, 0] for k in range(1, length // 4 + 1)]
    rec = probes(np.vstack([CENTRE, *layers]), np.eye(3))
    w = np.zeros((len(rec.ca), len(rec.ca)))
    w[:8, :8] = w[8:, 8:] = 1.0
    if length:
        w[4:8, 8:12] = w[8:12, 4:8] = strength
    np.fill_diagonal(w, 0)
    network = ir.weighted(rec.source, rec.ca, "anm12", w)
    row = measure(
        rec,
        network,
        dict(whole=rec.ca, centre=np.arange(8)),
        detail=True,
        check_covariance=True,
    )
    return dict(length=length, strength=strength, **row)


def controls():
    axis = nh.unit(np.array([2.0, -1.0, 3.0]))
    rotation = 2 * np.outer(axis, axis) - np.eye(3)
    return dict(
        original=rigid_controls(np.eye(3), np.zeros(3)),
        transformed=rigid_controls(rotation, [3, -4, 1]),
        terminal=[terminal(0, None)]
        + [terminal(n, strength) for n in (4, 8, 12) for strength in (1, 0.1, 0.01)],
    )
