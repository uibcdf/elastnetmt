"""Fixed-start HP35 minimizer controls for clustenm_reference.py."""

import hashlib
import json
import sys

import molsysmt as msm
import numpy as np
import openmm
from openmm import GBSAOBCForce, NonbondedForce, unit

from elastnetmt import pyunitwizard as puw
from elastnetmt._private.mechanics import (
    mechanical_fingerprint,
    minimization_report_record,
)

if __package__:
    from .optimizer_reference import compare_history, trace_context
else:
    from optimizer_reference import compare_history, trace_context

_BUDGET = 2200
_TOLERANCE = "10 kJ/mol/nm"
# (NonbondedForce, GBSAOBCForce) cutoff distances in nm. The last two
# treatments isolate the force terms on the same proposals.
_TREATMENTS = {
    "cutoff": (1.0, 1.0),
    "cutoff_1.2": (1.2, 1.2),
    "cutoff_1.5": (1.5, 1.5),
    "no_cutoff": (None, None),
    "nonbonded_cutoff_only": (1.0, None),
    "gbsa_cutoff_only": (None, 1.0),
}


def _system(template, cutoffs, *, groups=False):
    system = msm.copy(template)
    for group, (kind, cutoff) in enumerate(
        zip((NonbondedForce, GBSAOBCForce), cutoffs, strict=True), start=1
    ):
        [force] = [f for f in system.getForces() if isinstance(f, kind)]
        if cutoff is None:
            force.setNonbondedMethod(kind.NoCutoff)
        else:
            force.setNonbondedMethod(kind.CutoffNonPeriodic)
            force.setCutoffDistance(cutoff * unit.nanometer)
        if groups:
            force.setForceGroup(group)
    return system


def _context(system, start, *, platform="CPU"):
    context = msm.convert(
        system,
        to_form="openmm.Context",
        coordinates=puw.quantity(start[None], "nm"),
        platform=platform,
        temperature=puw.quantity(300, "kelvin"),
        friction=puw.quantity(1, "1/ps"),
        time_step=puw.quantity(0.002, "ps"),
    )
    if (
        platform == "CPU"
        and context.getPlatform().getPropertyValue(context, "Threads") != "1"
    ):
        raise ValueError("Set OPENMM_CPU_THREADS=1 for the HP35 reference")
    return context


def _reset(context, start, seed):
    context.getIntegrator().setRandomNumberSeed(seed)
    context.reinitialize(preserveState=False)
    msm.set(context, coordinates=puw.quantity(start[None], "nm"))
    np.testing.assert_array_equal(_coordinates(context), start)


def _coordinates(context):
    return puw.get_value(msm.get(context, coordinates=True), to_unit="nm")[0].copy()


def _energy(context, groups=None):
    energy = msm.molecular_mechanics.get_potential_energy(context, force_groups=groups)
    return float(puw.get_value(energy, to_unit="kJ/mol"))


def _distances(xyz):
    distances = msm.structure.get_distances(puw.quantity(xyz, "nm"), pbc=False)
    return puw.get_value(distances, to_unit="nm")


def _constraint_errors(system, raw, projected):
    bonds = [
        system.getConstraintParameters(i) for i in range(system.getNumConstraints())
    ]
    first, second, lengths = zip(*bonds, strict=True)
    targets = np.array([length.value_in_unit(unit.nanometer) for length in lengths])
    distances = _distances(np.stack((raw, projected)))[:, first, second]
    return np.max(np.abs(distances / targets - 1), axis=1)


def _phases(rows):
    """Summarize each penalty phase without treating the local iteration as global."""
    phases = []
    for row in rows:
        strength = row["constraint_penalty_strength_kj_mol_nm2"]
        if not phases or strength != phases[-1]["strength_kj_mol_nm2"]:
            phases.append(
                {
                    "strength_kj_mol_nm2": strength,
                    "first_callback": row["callback_index"],
                    "initial_gradient_rms_kj_mol_nm": row[
                        "objective_gradient_rms_kj_mol_nm"
                    ],
                    "initial_potential_kj_mol": row["potential_energy_kj_mol"],
                }
            )
        phases[-1].update(
            last_callback=row["callback_index"],
            last_gradient_rms_kj_mol_nm=row["objective_gradient_rms_kj_mol_nm"],
            last_potential_kj_mol=row["potential_energy_kj_mol"],
            last_penalty_kj_mol=row["constraint_penalty_energy_kj_mol"],
            last_relative_error=row["max_relative_constraint_error"],
        )
    return phases


def _attempt(context, start, index, seed):
    """Compare two independent resets at the same proposal and integrator seed."""
    _reset(context, start, seed)
    result = msm.molecular_mechanics.potential_energy_minimization(
        context,
        force_tolerance=_TOLERANCE,
        max_iterations=_BUDGET,
        history_stride=1,
        return_report=True,
        in_place=True,
    )
    report = minimization_report_record(result["report"])
    projected = _coordinates(context)
    energy = _energy(context)

    _reset(context, start, seed)
    native = trace_context(context, _BUDGET, _TOLERANCE, retain_endpoint=True)
    comparison = compare_history(report, native, 1)
    raw = native["endpoint_nm"]
    errors = _constraint_errors(context.getSystem(), raw, projected)
    np.testing.assert_allclose(
        errors,
        [report["last_reported_constraint_error"], report["final_constraint_error"]],
        atol=1e-12,
        rtol=1e-12,
    )
    matched = native["stop_reason"] == "engine_returned"
    if matched:
        np.testing.assert_array_equal(_coordinates(context), projected)
        np.testing.assert_equal(_energy(context), energy)
    observations = native["rows"]
    return (
        {
            "structure_index": index,
            "integrator_seed": seed,
            "initial_coordinates_sha256": hashlib.sha256(
                start.astype("<f8").tobytes()
            ).hexdigest(),
            "projected_potential_kj_mol": energy,
            "native_endpoint_checked": matched,
            "history_comparison": comparison,
            "phases": _phases(observations),
        },
        observations,
        (native["previous_nm"], raw, projected),
    )


def _straddle(raw, pair, distances, width):
    """Move one atom radially and verify that exactly one distance crosses 1 nm."""
    i, j = pair
    direction = (raw[i] - raw[j]) / distances[i, j]
    sides = []
    for target in (1 - width, 1 + width):
        shift = puw.quantity((target - distances[i, j]) * direction, "nm")
        moved = msm.structure.translate(
            puw.quantity(raw[None], "nm"), selection=[i], translation=shift
        )
        sides.append(puw.get_value(moved, to_unit="nm")[0])
    xyz = np.stack(sides)
    measured = _distances(xyz)
    np.testing.assert_allclose(
        measured[:, i, j], [1 - width, 1 + width], atol=1e-14, rtol=0
    )
    changed = (measured[0] < 1) != (measured[1] < 1)
    np.testing.assert_array_equal(np.argwhere(np.triu(changed, 1)), [pair])
    return xyz


def _force_deltas(system, xyz, platform):
    context = _context(system, xyz[0], platform=platform)
    energies = []
    for coordinates in xyz:
        msm.set(context, coordinates=puw.quantity(coordinates[None], "nm"))
        energies.append([_energy(context, [group]) for group in (0, 1, 2)])
    return dict(
        zip(
            ("other", "nonbonded", "gbsa"), np.subtract(*energies).tolist(), strict=True
        )
    )


def _boundary_probe(template, previous, raw, projected):
    """Evaluate individual force groups on identical, unprojected structures."""
    distances = _distances(raw[None])[0]
    first, second = np.triu_indices(len(raw), 1)
    closest = np.argmin(np.abs(distances[first, second] - 1))
    pair = int(first[closest]), int(second[closest])

    def distance(xyz):
        if xyz is None:
            return None
        values = msm.structure.get_distances(
            puw.quantity(xyz[None], "nm"),
            selection=[pair[0]],
            selection_2=[pair[1]],
            pbc=False,
        )
        return float(puw.get_value(values, to_unit="nm").item())

    samples = []
    for width in (2e-6, 2.5e-7):
        xyz = _straddle(raw, pair, distances, width)
        deltas = {}
        for name in ("cutoff", "no_cutoff"):
            system = _system(template, _TREATMENTS[name], groups=True)
            deltas[name] = {
                platform: _force_deltas(system, xyz, platform)
                for platform in ("CPU", "Reference")
            }
        samples.append({"half_width_nm": width, "inside_minus_outside_kj_mol": deltas})
    return {
        "atom_indices": list(pair),
        "previous_distance_nm": distance(previous),
        "distance_nm": float(distances[pair]),
        "projected_distance_nm": distance(projected),
        "samples": samples,
    }


def study(template, starts, trace_path, *, seed):
    """Compare the two first-generation proposals on the prepared HP35 atom axis."""
    if trace_path is not None and trace_path.exists():
        raise FileExistsError(trace_path)
    initial = mechanical_fingerprint(template)
    cases = {}
    traces = {}
    for name, cutoffs in _TREATMENTS.items():
        system = _system(template, cutoffs)
        context = _context(system, starts[0])
        reps = []
        traces[name] = []
        for index, start in enumerate(starts, start=1):
            rep, rows, stops = _attempt(context, start, index, seed + 2 * index - 1)
            if name == "cutoff":
                rep["boundary_probe"] = _boundary_probe(template, *stops)
            reps.append(rep)
            traces[name].append(rows)
        cases[name] = {
            "nonbonded_cutoff_nm": cutoffs[0],
            "gbsa_cutoff_nm": cutoffs[1],
            "system_sha256": mechanical_fingerprint(system),
            "representatives": reps,
        }
        del context
        print(f"Completed {name}", file=sys.stderr, flush=True)
    np.testing.assert_equal(mechanical_fingerprint(template), initial)
    np.testing.assert_equal(cases["cutoff"]["system_sha256"], initial)
    payload = json.dumps(traces, allow_nan=False).encode("utf-8")
    if trace_path is not None:
        with trace_path.open("xb") as target:
            target.write(payload)
    return {
        "openmm_version": openmm.__version__,
        "molsysmt_version": msm.__version__,
        "traces_sha256": hashlib.sha256(payload).hexdigest(),
        "minimization_platform": "CPU",
        "cpu_threads": 1,
        "atoms": template.getNumParticles(),
        "constraints": template.getNumConstraints(),
        "max_iterations": _BUDGET,
        "force_tolerance": _TOLERANCE,
        "cases": cases,
    }
