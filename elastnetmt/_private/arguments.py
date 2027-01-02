"""Reusable value contracts for public ENM operations."""

from collections.abc import Mapping
from numbers import Integral, Real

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


def tree_paths(value):
    """Check ordered, distinct simple paths for one directed endpoint pair."""
    if value is None:
        return None

    def sequence(items):
        if (
            not isinstance(items, (list, tuple, np.ndarray))
            or (isinstance(items, np.ndarray) and items.ndim == 0)
            or not len(items)
        ):
            invalid("paths", "a nonempty sequence of paths of model node positions")
        return items

    paths = []
    seen = set()
    for row in sequence(value):
        nodes = tuple(integer(node, "paths") for node in sequence(row))
        if len(nodes) < 2 or len(set(nodes)) != len(nodes):
            invalid(
                "paths", "at least two distinct nodes and no repeated node per path"
            )
        if paths and (nodes[0], nodes[-1]) != (paths[0][0], paths[0][-1]):
            invalid("paths", "the same ordered endpoints for all paths")
        if nodes in seen:
            invalid("paths", "each path at most once")
        seen.add(nodes)
        paths.append(list(nodes))
    return paths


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


def length_array(value, name):
    """Digest a signed length array into nanometers."""
    if value is None:
        return None
    try:
        quantity = puw.ensure_quantity(value, dimensionality={"[L]": 1})
        magnitude = np.asarray(puw.get_value(quantity, to_unit="nm"))
    except (QuantityArgumentError, TypeError, ValueError) as exc:
        try:
            invalid(name, "finite signed values with explicit length units")
        except ArgumentError as error:
            raise error from exc
    if magnitude.dtype.kind not in "iuf":
        invalid(name, "finite real values with explicit length units")
    with np.errstate(over="ignore"):
        magnitude = np.asarray(magnitude, dtype=float)
    if not np.isfinite(magnitude).all():
        invalid(name, "finite real values with explicit length units")
    return magnitude


def _real_scalar_array(value, name):
    try:
        array = np.asarray(value)
        if array.dtype.kind in "iuf":
            with np.errstate(over="ignore"):
                array = array.astype(float, copy=False)
            if array.size and np.isfinite(array).all():
                return array
    except (TypeError, ValueError, OverflowError):
        pass
    invalid(name, "a nonempty array of finite real values")


def normalized_force_array(forces):
    """Check units before NumPy can discard them, including on individual rows."""

    def check_units(value):
        if isinstance(value, (tuple, list)):
            for item in value:
                check_units(item)
        elif not isinstance(value, Real) and puw.is_quantity(value):
            invalid("forces", "numerical vectors in normalized spring units")

    check_units(forces)
    return _real_scalar_array(forces, "forces")


def dimensionless_weights(value, name):
    """Convert a quantity before allowing NumPy to read the weight array."""
    if puw.is_quantity(value):
        try:
            return puw.get_value(value, to_unit="dimensionless")
        except (QuantityArgumentError, TypeError, ValueError):
            invalid(name, "dimensionless weights")
    return value


def digest_modal_coefficients(value):
    if value is None:
        return None
    value = dimensionless_weights(value, "modal_coefficients")
    return _real_scalar_array(value, "modal_coefficients")


def digest_scalar_values(value):
    unit = None
    if puw.is_quantity(value):
        value, unit = puw.get_value_and_unit(value)
    return _real_scalar_array(value, "scalar_values"), unit


def digest_modes(modes):
    values = np.asarray(modes, dtype=object)
    if values.ndim == 0:
        values = values.reshape(1)
    if values.ndim != 1 or not 1 <= len(values) <= 3:
        invalid("modes", "one to three distinct positive-spectrum mode indices")
    indices = tuple(integer(value, "modes") for value in values)
    if len(set(indices)) != len(indices):
        invalid("modes", "distinct zero-based mode indices")
    return indices


def digest_grid_shape(value):
    if value is None:
        return None
    counts = np.atleast_1d(np.asarray(value, dtype=object))
    if counts.ndim != 1 or not 1 <= len(counts) <= 3:
        invalid("grid_shape", "one to three positive integer axis sizes")
    return tuple(integer(count, "grid_shape", minimum=1) for count in counts)


def digest_clustering(clustering):
    if not isinstance(clustering, str) or clustering not in ("leader", "average"):
        invalid("clustering", "leader or average")
    return clustering


def digest_representative(representative):
    if representative is not None and (
        not isinstance(representative, str) or representative not in ("medoid", "prody")
    ):
        invalid("representative", "None, medoid or prody")
    return representative


def digest_weights(weights, *, argument="weights"):
    if weights is None:
        return None
    values = np.asarray(weights, dtype=object)
    if values.ndim == 0:
        values = values.reshape(1)
    if values.ndim != 1 or any(
        not isinstance(value, Real) or isinstance(value, (bool, np.bool_))
        for value in values
    ):
        invalid(argument, "one dimensionless real weight per selected mode")
    try:
        with np.errstate(over="ignore"):
            values = np.asarray(values, dtype=float)
    except (OverflowError, TypeError, ValueError):
        invalid(argument, "finite dimensionless weights")
    if not np.isfinite(values).all():
        invalid(argument, "finite dimensionless weights")
    return values


def digest_relative_coefficients(coefficients):
    if coefficients is None:
        return None
    values = np.asarray(coefficients, dtype=object)
    if values.ndim != 2 or not values.size:
        invalid(
            "relative_coefficients", "a nonempty table of signed dimensionless weights"
        )
    return np.stack(
        [digest_weights(row, argument="relative_coefficients") for row in values]
    )


def digest_reconstruction(reconstruction):
    if reconstruction is not None and (
        not isinstance(reconstruction, str)
        or reconstruction not in ("lindelint", "radial", "residue", "rigid_blocks")
    ):
        invalid("reconstruction", "lindelint, radial, residue or rigid_blocks")
    return reconstruction


def digest_distribution(value):
    if value is not None and (
        not isinstance(value, str) or value not in ("uniform", "gaussian")
    ):
        invalid("distribution", "uniform or gaussian")
    return value


def digest_direction(direction):
    if not isinstance(direction, str) or direction not in (
        "both",
        "positive",
        "negative",
    ):
        invalid("direction", "both, positive or negative")
    return direction


def digest_strategy(strategy):
    if not isinstance(strategy, str) or strategy not in (
        "one_way",
        "alternating",
        "both_ways",
    ):
        invalid("strategy", "one_way, alternating or both_ways")
    return strategy


def mechanical_quantity(value, name, unit, *, allow_zero=False):
    try:
        # The solver fixes the target unit. A caller may have no angular
        # standard for ratios such as squared length per squared radian.
        quantity = puw.ensure_quantity(value, standardized=False)
        magnitude = np.asarray(puw.get_value(quantity, to_unit=unit))
    except (QuantityArgumentError, TypeError, ValueError):
        invalid(name, f"a scalar with explicit units compatible with {unit}")
    if (
        magnitude.ndim
        or magnitude.dtype.kind not in "iuf"
        or not np.isfinite(magnitude)
    ):
        invalid(name, f"a finite scalar in {unit}")
    if magnitude < 0 or (magnitude == 0 and not allow_zero):
        invalid(
            name, f"a {'nonnegative' if allow_zero else 'positive'} scalar in {unit}"
        )
    return float(magnitude)


def nodal_molar_masses(value, n_nodes):
    """Convert positive explicit particle or molar masses to g/mol."""
    try:
        quantity = puw.ensure_quantity(value)
        if puw.are_compatible(quantity, puw.unit("g/mol")):
            masses = puw.get_value(quantity, to_unit="g/mol")
        elif puw.are_compatible(quantity, puw.unit("g")):
            masses = puw.get_value(quantity, to_unit="g") * 6.02214076e23
        else:
            invalid(
                "masses", "explicit particle or molar masses per ordered model node"
            )
    except (QuantityArgumentError, TypeError, ValueError):
        invalid("masses", "explicit particle or molar masses per ordered model node")
    masses = np.asarray(masses)
    if (
        masses.shape != (n_nodes,)
        or masses.dtype.kind not in "iuf"
        or not np.isfinite(masses).all()
        or np.any(masses <= 0)
    ):
        invalid("masses", "one positive finite mass per ordered model node")
    return masses.astype(float, copy=False)


def digest_initialization(value):
    if not isinstance(value, str) or value not in (
        "lindelint",
        "residue",
        "previous",
        "rigid_blocks",
        "proposal",
    ):
        invalid(
            "initialization", "lindelint, residue, previous, rigid_blocks or proposal"
        )
    return value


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


def digest_interpolation_cache(interpolation_cache):
    from .interpolation import ModeInterpolationCache

    if interpolation_cache is not None and not isinstance(
        interpolation_cache, ModeInterpolationCache
    ):
        invalid("interpolation_cache", "a ModeInterpolationCache instance")
    return interpolation_cache


def digest_interpolation_scope(interpolation_scope):
    if not isinstance(interpolation_scope, str) or interpolation_scope not in (
        "global",
        "chain",
        "component",
    ):
        invalid("interpolation_scope", "one of global, chain or component")
    return interpolation_scope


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


def digest_zero_tolerance(value):
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not np.isfinite(value)
        or value < 0
    ):
        invalid("zero_tolerance", "a finite nonnegative absolute tolerance")
    return float(value)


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


def digest_apop_preset(value):
    if value is not None and value not in ("reference", "published", "elastnetmt"):
        invalid("apop_preset", "reference, published, elastnetmt or None")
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


def component_nodes(value, name):
    """A required selection or integer positions on a prepared network."""
    if isinstance(value, str):
        return text(value, name)
    if value is None:
        invalid(name, "a selection or distinct model node positions")
    if isinstance(value, (tuple, list)):
        for item in value:
            integer(item, name)
    return node_axis(value, name)


def partner_response_input(value, name):
    from os import PathLike

    from ..partners import PartnerResponse

    if not isinstance(value, (PartnerResponse, str, PathLike)):
        invalid(name, "a PartnerResponse or the path to a partner response archive")
    return value


def digest_reference(value, caller=None):
    from argdigest.core.caller import caller_matches

    if (
        caller_matches(caller, ".compare_b_factor_errors")
        or caller_matches(caller, ".compare_contact_changes")
        or caller_matches(caller, ".compare_anchored_scans")
        or caller_matches(caller, ".compare_configurational_work")
        or caller_matches(caller, ".compare_spanning_tree_paths")
        or caller_matches(caller, ".compare_partner_fluctuations")
        or caller_matches(caller, ".compare_partner_mutation_cycle")
    ):
        return value
    if caller_matches(caller, ".compare_partner_effects"):
        return partner_response_input(value, "reference")
    return None if value is None else text(value, "reference")


def digest_variant(value, caller=None):
    from argdigest.core.caller import caller_matches

    if (
        caller_matches(caller, ".compare_b_factor_errors")
        or caller_matches(caller, ".compare_contact_changes")
        or caller_matches(caller, ".compare_anchored_scans")
        or caller_matches(caller, ".compare_configurational_work")
        or caller_matches(caller, ".compare_spanning_tree_paths")
        or caller_matches(caller, ".compare_partner_fluctuations")
    ):
        return value
    return partner_response_input(value, "variant")


def digest_other_nodes(value, caller=None):
    from argdigest.core.caller import caller_matches

    if value is not None and caller_matches(caller, ".scan_anchored_fluctuations"):
        return component_nodes(value, "other_nodes")
    return node_axis(value, "other_nodes")


def digest_nodes(value, caller=None):
    from argdigest.core.caller import caller_matches

    if caller_matches(caller, ".scan_anchored_fluctuations"):
        return component_nodes(value, "nodes")
    if value is not None and (
        caller_matches(caller, ".compare_contact_changes")
        or caller_matches(caller, ".find_spanning_tree_paths")
        or caller_matches(caller, ".compare_partner_fluctuations")
        or caller_matches(caller, ".compare_partner_mutation_cycle")
        or caller_matches(caller, ".perturb_contacts")
    ):
        return component_nodes(value, "nodes")
    return node_axis(value, "nodes")


def digest_alignment_nodes(value, caller=None):
    from argdigest.core.caller import caller_matches

    if value is not None and (
        caller_matches(caller, ".compare_contact_changes")
        or caller_matches(caller, ".perturb_contacts")
    ):
        return component_nodes(value, "alignment_nodes")
    return node_axis(value, "alignment_nodes")


def digest_component(value, name, caller):
    from argdigest.core.caller import caller_matches

    if isinstance(value, Mapping) and caller_matches(
        caller, ".compare_partner_mutation_cycle"
    ):
        return {key: component_nodes(axis, name) for key, axis in value.items()}
    return component_nodes(value, name)


ARGUMENT_DIGESTERS = {
    "molecular_system": molecular_system,
    "selection": lambda value: None if value is None else text(value, "selection"),
    "syntax": lambda value: None if value is None else text(value, "syntax"),
    "structure_index": lambda value: integer(value, "structure_index"),
    "lattice_shell": lambda value: integer(value, "lattice_shell"),
    "cutoff": digest_cutoff,
    "engine": digest_engine,
    "skip_digestion": lambda value: boolean(value, "skip_digestion"),
    "pbc": lambda value: boolean(value, "pbc"),
    "spring": lambda value: value,
    "bending_ratio": lambda value: area_ratio(value, "bending_ratio"),
    "twist_ratio": lambda value: area_ratio(value, "twist_ratio"),
    "nodes": digest_nodes,
    "site_nodes": lambda value: component_nodes(value, "site_nodes"),
    "reporter_nodes": lambda value: component_nodes(value, "reporter_nodes"),
    "reporter_atoms": lambda value: (
        None if value is None else component_nodes(value, "reporter_atoms")
    ),
    "control_nodes": lambda value: (
        None if value is None else component_nodes(value, "control_nodes")
    ),
    "distance_tolerance": lambda value: length(value, "distance_tolerance"),
    "degree_tolerance": lambda value: integer(value, "degree_tolerance"),
    "receptor": lambda value, caller=None: digest_component(value, "receptor", caller),
    "partner": lambda value, caller=None: digest_component(value, "partner", caller),
    "single_a": lambda value: value,
    "cycle": lambda value: value,
    "cycles": lambda value: value,
    "zero_tolerance": digest_zero_tolerance,
    "single_b": lambda value: value,
    "double": lambda value: value,
    "variant_receptor": lambda value: (
        None if value is None else component_nodes(value, "variant_receptor")
    ),
    "variant_partner": lambda value: (
        None if value is None else component_nodes(value, "variant_partner")
    ),
    "reduced_partner": lambda value: (
        None if value is None else component_nodes(value, "reduced_partner")
    ),
    "footprint": lambda value: (
        None if value is None else component_nodes(value, "footprint")
    ),
    "match_interface_weight": lambda value: boolean(value, "match_interface_weight"),
    "match_effective_stiffness": lambda value: boolean(
        value, "match_effective_stiffness"
    ),
    "sources": lambda value: node_axis(value, "sources"),
    "receivers": lambda value: node_axis(value, "receivers"),
    "forces": lambda value: value,
    "include_vectors": lambda value: boolean(value, "include_vectors"),
    "batch_size": lambda value: integer(value, "batch_size", 1),
    "rank_tolerance": eigen_tolerance,
    "relative_tolerance": lambda value: value,
    "target_pair_variance": lambda value: value,
    "regularization": lambda value: value,
    "target_system": lambda value: value,
    "alignment_nodes": digest_alignment_nodes,
    "n_domains": lambda value: value,
    "max_domains": lambda value: integer(value, "max_domains", 1),
    "n_components": lambda value: integer(value, "n_components", 1),
    "mode_windows": lambda value: value,
    "structure_indices": lambda value: value,
    "amplitudes": lambda value: length_array(value, "amplitudes"),
    "displacement": lambda value: value,
    "target_displacement": lambda value: length_array(value, "target_displacement"),
    "temperature": lambda value: value,
    "spring_constant": lambda value: value,
    "pairs": lambda value: value,
    "paths": tree_paths,
    "sites": lambda value: value,
    "stiffening": lambda value: value,
    "neighborhood_cutoff": lambda value: length(value, "neighborhood_cutoff"),
    "source_node": lambda value: integer(value, "source_node"),
    "target_node": lambda value: integer(value, "target_node"),
    "max_path_nodes": lambda value: integer(value, "max_path_nodes", 2),
    "max_paths": lambda value: integer(value, "max_paths", 1),
    "affinity": lambda value: value,
    "protected_pairs": lambda value: value,
    "model": lambda value: value,
    "reference_model": lambda value: value,
    "comparison": lambda value: value,
    "spectrum": lambda value: value,
    "other": lambda value: value,
    "other_nodes": digest_other_nodes,
    "target": molecular_system,
    "target_selection": lambda value: node_axis(value, "target_selection"),
    "target_structure_index": lambda value: integer(value, "target_structure_index"),
    "strategy": digest_strategy,
    "step_size": lambda value: length(value, "step_size"),
    "tolerance": lambda value: length(value, "tolerance"),
    "cluster_radius": lambda value: length(value, "cluster_radius"),
    "clustering": digest_clustering,
    "representative": digest_representative,
    "eigen_tolerance": eigen_tolerance,
    "dense_memory_mib": lambda value: value,
    "models": lambda value: value,
    "replicates": lambda value: value,
    "atom_maps": lambda value: value,
    "baseline": lambda value: text(value, "baseline"),
    "confidence": lambda value: value,
    "n_resamples": lambda value: integer(value, "n_resamples", 2),
    "solver": digest_solver,
    "max_iterations": lambda value: integer(value, "max_iterations", 1),
    "max_steps": lambda value: integer(value, "max_steps", 1),
    "generations": lambda value: integer(value, "generations", 1),
    "samples_per_parent": lambda value: integer(value, "samples_per_parent", 1),
    "max_parents": lambda value: integer(value, "max_parents", 1),
    "parents": lambda value: value,
    "observations": lambda value: value,
    "other_observations": lambda value: value,
    "proposal_observations": lambda value: value,
    "final_observations": lambda value: value,
    "relaxed_parent_observations": lambda value: value,
    "other_unresolved_edges": lambda value: value,
    "unresolved_edges": lambda value: value,
    "seed": lambda value: integer(value, "seed"),
    "refine": lambda value: value,
    "output_selection": lambda value: node_axis(value, "output_selection"),
    "refinement_platform": lambda value: text(value, "refinement_platform"),
    "platform": lambda value: text(value, "platform"),
    "pockets": lambda value: value,
    "scan": lambda value: value,
    "covariance": lambda value: value,
    "atom_indices": lambda value: node_axis(value, "atom_indices"),
    "layout": lambda value: text(value, "layout"),
    "alignment": lambda value: text(value, "alignment"),
    "pca_vectors": lambda value: value,
    "observation": lambda value: None if value is None else text(value, "observation"),
    "scale_from": lambda value: value,
    "interface_scales": lambda value: value,
    "predictor": lambda value: text(value, "predictor"),
    "center_margin": lambda value: length(
        value, "center_margin", allow_none=True, minimum=-np.inf
    ),
    "min_lining_jaccard": lambda value: value,
    "access_state": lambda value: text(value, "access_state"),
    "contacts": lambda value: value,
    "bins": lambda value: value,
    "assembly": lambda value: text(value, "assembly"),
    "available_bins": lambda value: value,
    "balancing": lambda value: text(value, "balancing"),
    "map_source": lambda value: None if value is None else text(value, "map_source"),
    "region": lambda value: text(value, "region"),
    "path": lambda value: value,
    "resolution": lambda value: length(value, "resolution"),
    "mask": lambda value: value,
    "origin_mode": lambda value: text(value, "origin_mode"),
    "density_map": lambda value: value,
    "minimum_density_score": lambda value: value,
    "density_replacements": lambda value: integer(value, "density_replacements"),
    "basis": lambda value: value,
    "center": lambda value: value,
    "lattice_parameters": lambda value: value,
    "membrane": lambda value: value,
    "lags": lambda value: value,
    "relaxation_time": lambda value: value,
    "variants": lambda value: value,
    "torsion_angles": digest_torsion_angles,
    "minimum_intergroup_distance": lambda value: length(
        value, "minimum_intergroup_distance"
    ),
    "blocks": lambda value: value,
    "environment": molecular_system,
    "environment_selection": lambda value: node_axis(value, "environment_selection"),
    "environment_motion": lambda value: text(value, "environment_motion"),
    "masses": lambda value: value,
    "dihedral_quartets": lambda value: value,
    "torsional_spectrum": lambda value: value,
    "mode_amplitudes": lambda value: value,
    "max_torsion_change": lambda value: value,
    "reference_system": lambda value: value,
    "stage": lambda value: text(value, "stage"),
    "max_bond_change": lambda value: length(value, "max_bond_change"),
    "retain_environment": lambda value: boolean(value, "retain_environment"),
    "hydrophobicity": lambda value: value,
    "sparse": lambda value: boolean(value, "sparse"),
    "members": lambda value: value,
    "family": lambda value: value,
    "subfamilies": lambda value: value,
    "metric": lambda value: text(value, "metric"),
    "include_self": lambda value: boolean(value, "include_self"),
    "minimum_members": lambda value: integer(value, "minimum_members", 1),
    "member_selections": lambda value: value,
    "reference": digest_reference,
    "variant": digest_variant,
    "changes": lambda value: value,
    "reference_responses": lambda value: value,
    "member_responses": lambda value: value,
    "atom_map": lambda value: value,
    "source_atoms": lambda value: node_axis(value, "source_atoms"),
    "contact_coefficients": lambda value: value,
    "contact_pairs": lambda value: value,
    "contact_areas": lambda value: value,
    "atom_classes": lambda value: value,
    "interaction_matrix": lambda value: value,
    "surface_method": lambda value: text(value, "surface_method"),
    "encom_parameters": lambda value: value,
    "measure": lambda value: text(value, "measure"),
    "top_k": lambda value: integer(value, "top_k", 1),
    "network_kind": digest_network_kind,
    "correlations": lambda value: boolean(value, "correlations"),
    "matching": digest_matching,
    "apop_preset": digest_apop_preset,
    "pocket_spring": lambda value: value,
    "reference_modes": lambda value: integer(value, "reference_modes", 1),
    "candidate_modes": lambda value: integer(value, "candidate_modes", 1),
    "normalize": lambda value: boolean(value, "normalize"),
    "interpolation_engine": digest_interpolation_engine,
    "interpolation_cache": digest_interpolation_cache,
    "interpolation_scope": digest_interpolation_scope,
    "stiffness": digest_stiffness,
    "n_modes": digest_n_modes,
    "bridging_modes": digest_n_modes,
    "mode": lambda value: integer(value, "mode"),
    "modes": digest_modes,
    "mode_indices": lambda value: None if value is None else digest_modes(value),
    "relative_coefficients": digest_relative_coefficients,
    "coefficients": lambda value: length_array(value, "coefficients"),
    "modal_coefficients": digest_modal_coefficients,
    "scalar_values": digest_scalar_values,
    "bounds": lambda value: length_array(value, "bounds"),
    "grid_shape": digest_grid_shape,
    "distribution": digest_distribution,
    "mean_rms": lambda value: length(value, "mean_rms", allow_none=True),
    "n_samples": lambda value: (
        None if value is None else integer(value, "n_samples", 1)
    ),
    "max_structures": lambda value: integer(value, "max_structures", 1),
    "max_samples": lambda value: integer(value, "max_samples", 1),
    "weights": digest_weights,
    "direction": digest_direction,
    "steps_per_direction": lambda value: integer(value, "steps_per_direction", 1),
    "reconstruction": digest_reconstruction,
    "samples": lambda value: value,
    "retain_proposal_coordinates": lambda value: boolean(
        value, "retain_proposal_coordinates"
    ),
    "projection_atoms": lambda value: value,
    "relaxed_parents": lambda value: value,
    "relaxed_parent_structure_indices": lambda value: value,
    "projection_fit_atoms": lambda value: value,
    "projection_distance": lambda value: length(value, "projection_distance"),
    "close_distance": lambda value: length(value, "close_distance"),
    "prepared_system": lambda value: value,
    "initialization": digest_initialization,
    "independent": lambda value: boolean(value, "independent"),
    "dynamics_steps": lambda value: integer(value, "dynamics_steps"),
    "require_convergence": lambda value: boolean(value, "require_convergence"),
    "minimization_iterations": lambda value: integer(
        value, "minimization_iterations", 1
    ),
    "max_restarts": lambda value: integer(value, "max_restarts"),
    "history_stride": lambda value: (
        None if value is None else integer(value, "history_stride", 1)
    ),
    "restraint_strength": lambda value: (
        mechanical_quantity(
            value, "restraint_strength", "kJ/mol/nm**2", allow_zero=True
        )
        if value is not None
        else None
    ),
    "force_tolerance": lambda value: mechanical_quantity(
        value, "force_tolerance", "kJ/mol/nm"
    ),
    "forcefield": lambda value: None if value is None else text(value, "forcefield"),
    "constraints": lambda value: None if value is None else text(value, "constraints"),
    "openmm_system": lambda value: value,
    "refined_path": lambda value: value,
    "window_structure_indices": lambda value: value,
    "production_steps": lambda value: integer(value, "production_steps", 1),
    "sample_stride": lambda value: integer(value, "sample_stride", 1),
    "time_step": lambda value: mechanical_quantity(value, "time_step", "ps"),
    "friction": lambda value: mechanical_quantity(value, "friction", "1/ps"),
    "steps_per_interval": lambda value: integer(value, "steps_per_interval", 1),
    "steps_per_update": lambda value: integer(value, "steps_per_update", 1),
    "equilibration_steps": lambda value: integer(value, "equilibration_steps"),
    "hold_steps": lambda value: integer(value, "hold_steps"),
    "release_steps": lambda value: integer(value, "release_steps"),
    "reverse": lambda value: boolean(value, "reverse"),
    "implicit_solvent": lambda value: (
        None if value is None else text(value, "implicit_solvent")
    ),
    "amplitude": lambda value: length(value, "amplitude"),
    "oscillation_steps": lambda value: integer(value, "oscillation_steps", 1),
    "min_cutoff": lambda value: length(value, "min_cutoff"),
    "max_cutoff": lambda value: length(value, "max_cutoff"),
    "steps": lambda value: integer(value, "steps", 2),
    "show_experimental": lambda value: boolean(value, "show_experimental"),
    "title": lambda value: text(value, "title"),
}
