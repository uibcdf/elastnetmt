"""Compare fixed-endpoint two-state paths for the matched 4AKE and 1AKE fixtures."""

import argparse
import hashlib
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np
import scipy
from scipy.optimize import minimize

import elastnetmt as enm

_SELECTION = 'chain_id == "A" and atom_name == "CA" and group_type == "amino acid"'
_FORCE_TOLERANCE = 2e-5
_PNM_PAPER = {
    "id": "doi:10.1016/j.jmb.2005.07.031",
    "type": "article",
    "title": "Large amplitude conformational change in proteins explored with a plastic network model: adenylate kinase",
    "doi": "10.1016/j.jmb.2005.07.031",
    "authors": ["Maragakis, Paul", "Karplus, Martin"],
    "year": 2005,
}


def _well(model, reference):
    i, j = np.nonzero(np.triu(model.contacts, 1))
    lengths = np.linalg.norm(reference[j] - reference[i], axis=1)
    return i, j, lengths


def _spring_energy(coordinates, well):
    i, j, equilibrium_lengths = well
    vectors = coordinates[j] - coordinates[i]
    lengths = np.linalg.norm(vectors, axis=1)
    extensions = lengths - equilibrium_lengths
    gradients = (extensions / lengths)[:, None] * vectors
    gradient = np.zeros_like(coordinates)
    np.add.at(gradient, i, -gradients)
    np.add.at(gradient, j, gradients)
    return 0.5 * (extensions @ extensions), gradient


def _potential(first, second, coupling):
    def evaluate(coordinates):
        left, left_gradient = _spring_energy(coordinates, first)
        right, right_gradient = _spring_energy(coordinates, second)
        gap = np.hypot(left - right, 2 * coupling)
        weight = 0.5 * (1 - (left - right) / gap)
        energy = 0.5 * (left + right - gap)
        return energy, weight * left_gradient + (1 - weight) * right_gradient

    return evaluate


def _optimize_path(potential, linear, strength):
    chord = linear[-1] - linear[0]
    chord /= np.linalg.norm(chord)
    shape = linear[1:-1].shape

    def project(offsets):
        axial = np.einsum("kij,ij->k", offsets, chord)
        return offsets - axial[:, None, None] * chord

    def build(offsets):
        path = linear.copy()
        path[1:-1] += project(offsets.reshape(shape))
        return path

    def objective(offsets):
        path = build(offsets)
        energies, gradient = zip(*(potential(x) for x in path[1:-1]), strict=True)
        segments = np.diff(path, axis=0)
        spring_energy = 0.5 * strength * np.sum(segments**2)
        spring_gradient = strength * (segments[:-1] - segments[1:])
        gradient = np.asarray(gradient) + spring_gradient
        return sum(energies) + spring_energy, project(gradient).ravel()

    zero = np.zeros(np.prod(shape))
    direction = np.random.default_rng(41).normal(size=zero.size)
    direction /= np.linalg.norm(direction)
    step = 1e-6 * direction
    exact = objective(zero)[1] @ direction
    numeric = (objective(step)[0] - objective(-step)[0]) / 2e-6
    np.testing.assert_allclose(exact, numeric, rtol=1e-5, atol=1e-8)
    result = minimize(
        objective,
        zero,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": 400, "ftol": 1e-15, "gtol": _FORCE_TOLERANCE},
    )
    path = build(result.x)
    np.testing.assert_array_equal(path[[0, -1]], linear[[0, -1]])
    force_max = float(np.max(np.abs(result.jac)))
    return path, {
        "continuity_strength": strength,
        "iterations": int(result.nit),
        "optimizer_converged": bool(result.success),
        "force_converged": force_max <= _FORCE_TOLERANCE,
        "maximum_projected_force_component": force_max,
        "joint_directional_derivative_error": float(abs(exact - numeric)),
    }


def _diagnose(path, potential, level):
    segments = np.diff(path, axis=0)
    stored_peak = max(potential(x)[0] for x in path) - level
    connected_peak = (
        max(
            potential(x + t * segment)[0]
            for x, segment in zip(path[:-1], segments, strict=True)
            for t in np.linspace(0, 1, 33)
        )
        - level
    )
    rms = np.sqrt(np.square(segments).sum(axis=2).mean(axis=1))
    neighboring = np.linalg.norm(np.diff(path, axis=1), axis=2)
    lower, upper = np.sort(neighboring[[0, -1]], axis=0)
    drift = max(0, (lower - neighboring).max(), (neighboring - upper).max())
    i, j = np.triu_indices(path.shape[1], k=2)
    nonadjacent = np.linalg.norm(path[:, i] - path[:, j], axis=2)
    return {
        "n_structures": len(path),
        "stored_peak": float(stored_peak),
        "connected_peak": float(connected_peak),
        "largest_nodal_rms_step_nm": float(rms.max()),
        "largest_neighbor_distance_drift_nm": float(drift),
        "closest_nonadjacent_pair_nm": float(nonadjacent.min()),
    }


def compare(reference_path, target_path):
    reference, target = (
        msm.convert(str(path), selection=_SELECTION, structure_indices=0)
        for path in (reference_path, target_path)
    )
    if not msm.compare(
        reference, target, atom_name=True, chain_id=True, group_id=True, group_name=True
    ):
        raise ValueError("The reference and target require matching chain-A Cα atoms")

    source_model, target_model = (
        enm.AnisotropicNetworkModel(
            system, selection="all", cutoff="12 angstrom", pbc=False
        )
        for system in (reference, target)
    )
    if source_model.n_nodes != 214:
        raise ValueError("The 4AKE and 1AKE fixtures require 214 Cα atoms")
    group_ids = np.asarray(msm.get(reference, element="atom", group_id=True), dtype=int)
    np.testing.assert_array_equal(group_ids, np.arange(1, 215))
    adaptive = enm.adaptive_anm(
        source_model,
        target,
        strategy="alternating",
        n_modes=20,
        step_size="2 angstrom",
        tolerance="0.1 angstrom",
        max_steps=14,
    )
    puw = enm.pyunitwizard
    start = puw.get_value(msm.get(reference, coordinates=True), to_unit="nm")[0]
    end = puw.get_value(adaptive.aligned_target_coordinates, to_unit="nm")
    adaptive_path = puw.get_value(
        msm.get(adaptive.molecular_system, coordinates=True), to_unit="nm"
    )
    np.testing.assert_array_equal(adaptive_path[[0, -1]], np.stack((start, end)))

    first, second = _well(source_model, start), _well(target_model, end)
    coupling = 0.01 * max(
        _spring_energy(end, first)[0], _spring_energy(start, second)[0]
    )
    potential = _potential(first, second, coupling)
    level = min(potential(start)[0], potential(end)[0])
    paths = []
    for count in (9, 17, 33):
        linear = np.linspace(start, end, count)
        strength = 3 * ((count - 1) / 16) ** 2
        path, fit = _optimize_path(potential, linear, strength)
        paths.append(
            {
                "linear": _diagnose(linear, potential, level),
                "joint_two_state": {**_diagnose(path, potential, level), **fit},
            }
        )
    return {
        "input_sha256": [
            hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (reference_path, target_path)
        ],
        "n_nodes": len(start),
        "well_edge_counts": [len(first[0]), len(second[0])],
        "coupling": float(coupling),
        "projected_force_tolerance": _FORCE_TOLERANCE,
        "adaptive_anm": {
            **_diagnose(adaptive_path, potential, level),
            "converged": adaptive.converged,
            "reason": adaptive.reason,
            "join_rmsd_nm": float(puw.get_value(adaptive.join_rmsd, to_unit="nm")),
        },
        "paths": paths,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="4AKE open-state fixture")
    parser.add_argument("target", type=Path, help="1AKE closed-state fixture")
    args = parser.parse_args()
    with (
        ackredit.capture("Fixed-endpoint two-state path control") as provenance,
        enm.attribution(),
    ):
        report = compare(args.reference, args.target)
        with ackredit.scope("MolSysMT endpoint preparation"):
            molsysmt_id = f"software:molsysmt:{msm.__version__}"
            ackredit.register_item(
                id=molsysmt_id,
                type="software",
                title="MolSysMT",
                version=msm.__version__,
                url="https://github.com/uibcdf/molsysmt",
                doi="10.5281/zenodo.1298752",
                authors=["Prada-Gracia, Diego", "Moreno-Vargas, Liliana M."],
            )
            ackredit.track_item(
                molsysmt_id,
                roles=["executed_software"],
                context={"software": "molsysmt", "version": msm.__version__},
            )
        with ackredit.scope("Two-state path optimization"):
            ackredit.register_item(**_PNM_PAPER)
            ackredit.track_item(_PNM_PAPER["id"], roles=["scientific_criterion"])
            scipy_id = f"software:scipy:{scipy.__version__}"
            ackredit.register_item(
                id=scipy_id,
                type="software",
                title="SciPy",
                version=scipy.__version__,
                url="https://scipy.org/",
            )
            ackredit.track_item(
                scipy_id,
                roles=["executed_software"],
                context={"software": "scipy", "version": scipy.__version__},
            )
    report["ackredit"] = provenance.attribution.to_dict()
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
