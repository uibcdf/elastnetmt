"""Reusable value contracts for public ENM operations."""

from numbers import Integral

import numpy as np
import pyunitwizard as puw
from pyunitwizard._private.exceptions import ArgumentError as QuantityArgumentError

from .smonitor import ArgumentError


def invalid(argument, requirement):
    raise ArgumentError(
        code="ENM-E001", extra={"argument": argument, "requirement": requirement}
    )


def integer(value, name, minimum=0):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        invalid(name, f"an integer greater than or equal to {minimum}")
    return int(value)


def text(value, name):
    if not isinstance(value, str) or not value.strip():
        invalid(name, "a nonempty string")
    return value


def length(value, name, allow_none=False, minimum=0):
    if allow_none and value is None:
        return None
    if isinstance(value, str) and value.strip().endswith(" A"):
        value = value.strip()[:-2] + " angstroms"
    try:
        quantity = puw.ensure_quantity(value, dimensionality={"[L]": 1})
        magnitude = puw.get_value(quantity, to_unit="nanometers")
        if np.ndim(magnitude) or not np.isfinite(magnitude) or magnitude < minimum:
            invalid(
                name, f"a finite scalar length greater than or equal to {minimum} nm"
            )
        return quantity
    except ArgumentError:
        raise
    except (QuantityArgumentError, ValueError, TypeError) as exc:
        try:
            invalid(name, "a scalar length with explicit compatible units")
        except ArgumentError as error:
            raise error from exc


def area_ratio(value, name):
    """Return an explicitly dimensioned nonnegative stiffness ratio in nm²."""
    try:
        quantity = puw.ensure_quantity(value, dimensionality={"[L]": 2})
        magnitude = puw.get_value(quantity, to_unit="nm**2")
    except (QuantityArgumentError, TypeError, ValueError) as exc:
        try:
            invalid(
                name, "a nonnegative scalar stiffness ratio with squared-length units"
            )
        except ArgumentError as error:
            raise error from exc
    if np.ndim(magnitude) or not np.isfinite(magnitude) or magnitude < 0:
        invalid(
            name,
            "a finite nonnegative scalar stiffness ratio with squared-length units",
        )
    return float(magnitude)


def digest_engine(engine):
    if not isinstance(engine, str) or engine not in (
        "auto",
        "vectorized",
        "rust",
        "parallel",
        "gpu",
    ):
        invalid("engine", "one of auto, rust, vectorized, parallel or gpu")
    return engine


def digest_interpolation_engine(interpolation_engine):
    if not isinstance(interpolation_engine, str) or interpolation_engine not in (
        "auto",
        "vectorized",
        "parallel",
        "gpu",
    ):
        invalid("interpolation_engine", "one of auto, vectorized, parallel or gpu")
    return interpolation_engine


def digest_cutoff(cutoff):
    if isinstance(cutoff, str) and cutoff == "all":
        return cutoff
    quantity = length(cutoff, "cutoff", allow_none=True)
    if quantity is not None and puw.get_value(quantity, to_unit="nanometers") <= 0:
        invalid("cutoff", "a positive scalar length")
    return quantity


def digest_n_modes(n_modes):
    return (
        n_modes
        if isinstance(n_modes, str) and n_modes == "all"
        else integer(n_modes, "n_modes", 1)
    )


def digest_torsion_angles(torsion_angles):
    """Validate optional distinct pairs of explicit χ1/χ2 angles in degrees."""
    if torsion_angles is None:
        return None
    if not puw.is_quantity(torsion_angles) or not puw.are_compatible(
        torsion_angles, "degree"
    ):
        invalid("torsion_angles", "an angular quantity with one row per χ1/χ2 pair")
    values = np.asarray(puw.get_value(torsion_angles, to_unit="degree"))
    if (
        values.ndim != 2
        or values.shape[1] != 2
        or not len(values)
        or values.dtype.kind not in "iuf"
        or not np.isfinite(values).all()
    ):
        invalid("torsion_angles", "one or more finite χ1/χ2 angle pairs")
    values = values.astype(float)
    wrapped = (values + 180.0) % 360.0 - 180.0
    if len(np.unique(wrapped, axis=0)) != len(values):
        invalid("torsion_angles", "distinct χ1/χ2 pairs modulo a full rotation")
    return wrapped


def eigen_tolerance(value):
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, (int, float, np.integer, np.floating))
        or not 0 < value < 1
    ):
        invalid("eigen_tolerance", "a relative tolerance strictly between zero and one")
    return float(value)


def digest_solver(solver):
    if not isinstance(solver, str) or solver not in ("shift-invert", "lanczos"):
        invalid("solver", "one of shift-invert or lanczos")
    return solver


def digest_network_kind(value):
    if not isinstance(value, str) or value not in ("anm", "gnm"):
        invalid("network_kind", "one of anm or gnm")
    return value


def digest_matching(value):
    if not isinstance(value, str) or value not in ("one-to-one", "independent"):
        invalid("matching", "one of one-to-one or independent")
    return value


def digest_stiffness(stiffness):
    if stiffness is not None:
        invalid("stiffness", "None; physical stiffness calibration is not implemented")
    return None


def boolean(value, name):
    if not isinstance(value, bool):
        invalid(name, "a boolean")
    return value


def molecular_system(value):
    if value is None:
        invalid("molecular_system", "a molecular system")
    return value


def node_axis(value, name):
    from .network_analysis import positions

    return positions(value, name)


ARGUMENT_DIGESTERS = {
    "molecular_system": molecular_system,
    "selection": lambda value: None if value is None else text(value, "selection"),
    "syntax": lambda value: None if value is None else text(value, "syntax"),
    "structure_index": lambda value: integer(value, "structure_index"),
    "cutoff": digest_cutoff,
    "engine": digest_engine,
    "skip_digestion": lambda value: boolean(value, "skip_digestion"),
    "pbc": lambda value: boolean(value, "pbc"),
    "spring": lambda value: value,
    "bending_ratio": lambda value: area_ratio(value, "bending_ratio"),
    "twist_ratio": lambda value: area_ratio(value, "twist_ratio"),
    "nodes": lambda value: node_axis(value, "nodes"),
    "sources": lambda value: node_axis(value, "sources"),
    "receivers": lambda value: node_axis(value, "receivers"),
    "forces": lambda value: value,
    "displacement": lambda value: value,
    "temperature": lambda value: value,
    "spring_constant": lambda value: value,
    "pairs": lambda value: value,
    "model": lambda value: value,
    "other": lambda value: value,
    "other_nodes": lambda value: node_axis(value, "other_nodes"),
    "target": molecular_system,
    "target_selection": lambda value: node_axis(value, "target_selection"),
    "step_size": lambda value: length(value, "step_size"),
    "tolerance": lambda value: length(value, "tolerance"),
    "cluster_radius": lambda value: length(value, "cluster_radius"),
    "eigen_tolerance": eigen_tolerance,
    "solver": digest_solver,
    "max_iterations": lambda value: integer(value, "max_iterations", 1),
    "max_steps": lambda value: integer(value, "max_steps", 1),
    "generations": lambda value: integer(value, "generations", 1),
    "samples_per_parent": lambda value: integer(value, "samples_per_parent", 1),
    "max_parents": lambda value: integer(value, "max_parents", 1),
    "seed": lambda value: integer(value, "seed"),
    "refine": lambda value: value,
    "output_selection": lambda value: node_axis(value, "output_selection"),
    "refinement_platform": lambda value: text(value, "refinement_platform"),
    "pockets": lambda value: value,
    "variants": lambda value: value,
    "torsion_angles": digest_torsion_angles,
    "minimum_intergroup_distance": lambda value: length(
        value, "minimum_intergroup_distance"
    ),
    "blocks": lambda value: value,
    "environment": molecular_system,
    "environment_selection": lambda value: node_axis(value, "environment_selection"),
    "masses": lambda value: value,
    "hydrophobicity": lambda value: value,
    "sparse": lambda value: boolean(value, "sparse"),
    "members": lambda value: value,
    "member_selections": lambda value: value,
    "reference": lambda value: None if value is None else text(value, "reference"),
    "reference_responses": lambda value: value,
    "member_responses": lambda value: value,
    "atom_map": lambda value: value,
    "source_atoms": lambda value: node_axis(value, "source_atoms"),
    "measure": lambda value: text(value, "measure"),
    "top_k": lambda value: integer(value, "top_k", 1),
    "network_kind": digest_network_kind,
    "correlations": lambda value: boolean(value, "correlations"),
    "matching": digest_matching,
    "pocket_spring": lambda value: value,
    "reference_modes": lambda value: integer(value, "reference_modes", 1),
    "candidate_modes": lambda value: integer(value, "candidate_modes", 1),
    "normalize": lambda value: boolean(value, "normalize"),
    "interpolation_engine": digest_interpolation_engine,
    "stiffness": digest_stiffness,
    "n_modes": digest_n_modes,
    "mode": lambda value: integer(value, "mode"),
    "amplitude": lambda value: length(value, "amplitude"),
    "oscillation_steps": lambda value: integer(value, "oscillation_steps", 1),
    "min_cutoff": lambda value: length(value, "min_cutoff"),
    "max_cutoff": lambda value: length(value, "max_cutoff"),
    "steps": lambda value: integer(value, "steps", 2),
    "show_experimental": lambda value: boolean(value, "show_experimental"),
    "title": lambda value: text(value, "title"),
}
