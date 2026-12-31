"""Static reduction and additive predictions for a mapped mutation cycle."""

from dataclasses import dataclass

import numpy as np

from ..partner_mutation_cycle import _STATES
from .arguments import invalid
from .engines import build_edge_operator, diagonalize_rust
from .network_analysis import coordinate_digest, coordinates_axis
from .smonitor import DegenerateNetworkError, InvalidSpectrumError
from .spectral import validate_spectrum


@dataclass(frozen=True)
class Graph:
    atoms: np.ndarray
    edges: np.ndarray
    weights: np.ndarray
    coordinate_digest_nm: str


def graphs(cycle, context):
    """Recover native atom identities and weights from the recorded graphs."""
    results = {}
    for name in _STATES:
        role = "reference" if name == "reference" else "variant"
        pair = cycle.single_a if name == "reference" else getattr(cycle, name)
        graph = getattr(pair, context)
        metadata = getattr(graph, role + "_metadata")
        if (
            metadata["type"] not in ("GaussianNetworkModel", "AnisotropicNetworkModel")
            or metadata["spectrum"] != "complete"
        ):
            invalid("cycle", "complete positive modes in all eight graphs")
        results[name] = Graph(
            np.asarray(metadata["node_map"]["atom_index"], dtype=np.int64),
            getattr(graph, role + "_edges"),
            getattr(graph, role + "_weights"),
            metadata["coordinate_digest_nm"],
        )
    return results


@dataclass(frozen=True)
class Axes:
    retained: dict
    eliminated: dict
    complete: bool
    reporters: np.ndarray


def axes(cycle, networks):
    """Align all shared receptor sites, even those excluded as reporters."""
    ref = cycle.single_a.reference_receptor_atoms
    common = set(ref)
    maps = cycle.atom_maps
    for mapping in maps.values():
        common.intersection_update(mapping)
    keep = np.array([i for i in ref if i in common], dtype=np.int64)
    index = {atom: i for i, atom in enumerate(keep)}
    reporters = np.array([index.get(atom, -1) for atom in cycle.reference_atoms])
    retained = {"reference": keep}
    source = networks["reference"].atoms
    eliminated = {"reference": source[~np.isin(source, keep)]}
    complete = True
    for name, mapping in maps.items():
        atoms = networks[name].atoms
        retained[name] = np.array([mapping[i] for i in keep], dtype=np.int64)
        # A bijection is required only for adding raw operators. Without
        # one, each measured graph still relaxes its entire environment.
        if len(atoms) == len(source) and all(i in mapping for i in source):
            eliminated[name] = np.array(
                [mapping[i] for i in eliminated["reference"]], dtype=np.int64
            )
        else:
            complete = False
            eliminated[name] = atoms[~np.isin(atoms, retained[name])]
    return Axes(retained, eliminated, complete, reporters)


def common_geometry(cycle, networks, axis, xyz):
    """Verify each native coordinate digest after mapping from the full reference."""
    if cycle.alignment_atoms is None:
        if xyz is not None:
            invalid("cycle", "no Cartesian geometry for a scalar cycle")
        return None
    if xyz is None or not axis.complete:
        invalid("cycle", "a reference_model and complete ANM atom maps")
    source = cycle.single_a.with_partner.reference_metadata["node_map"]["atom_index"]
    if xyz.shape != (len(source), 3) or not np.isfinite(xyz).all():
        invalid("cycle", "the original finite ANM coordinates")
    positions = {atom: i for i, atom in enumerate(source)}
    indices = np.concatenate((axis.retained["reference"], axis.eliminated["reference"]))
    ordered = xyz[[positions[i] for i in indices]]
    for name, graph in networks.items():
        atoms = np.concatenate((axis.retained[name], axis.eliminated[name]))
        index = {atom: i for i, atom in enumerate(atoms)}
        native = ordered[[index[i] for i in graph.atoms]]
        if coordinate_digest(native) != graph.coordinate_digest_nm:
            invalid(
                "cycle", "identical mapped ANM coordinates in all four preparations"
            )
    return ordered


def _operator(graph, retained, eliminated):
    """Build a Kirchhoff matrix with the receptor first on the mapped axis."""
    atoms = np.concatenate((retained, eliminated))
    order = np.argsort(atoms)
    indices = order[np.searchsorted(atoms[order], graph.edges)]
    return build_edge_operator(
        len(atoms),
        np.sort(indices, axis=1).astype(np.int64),
        None,
        np.asarray(graph.weights, dtype=np.float64),
        1,
    )


def _hessian(kirchhoff, xyz):
    """Project scalar weights onto the same bond directions for every variant."""
    if xyz is None:
        return kirchhoff
    i, j = np.nonzero(np.triu(kirchhoff, 1))
    return build_edge_operator(
        len(xyz),
        np.column_stack((i, j)).astype(np.int64),
        xyz[j] - xyz[i],
        -kirchhoff[i, j],
        3,
    )


def _invalid(reason):
    raise InvalidSpectrumError(extra={"model": "mutation cycle", "reason": reason})


def check_operator(matrix, xyz=None):
    """Check the rigid null space, including rotations in the ANM frame."""
    scale = np.max(np.abs(matrix))
    tol = 64 * np.finfo(float).eps * len(matrix) * scale
    if xyz is None:
        residual = matrix.sum(axis=1)
    else:
        from ..torsion import _rigid_basis

        rigid, _, _ = _rigid_basis(xyz, np.ones(len(xyz)))
        residual = matrix @ rigid
    if (
        not np.isfinite(matrix).all()
        or np.max(np.abs(matrix - matrix.T)) > tol
        or np.max(np.abs(residual)) > tol
    ):
        _invalid("expected a finite symmetric operator preserving rigid motions")


def _relax(matrix, count, components):
    """Use the same dense Schur kernel and null-mode convention as model.reduce."""
    from .. import _rust

    count *= components
    if count == len(matrix):
        return matrix
    try:
        reduced, _ = _rust.relax(matrix, np.arange(count, dtype=np.int64), False)
    except ValueError as exc:
        _invalid(str(exc))
    if components == 1:
        np.fill_diagonal(reduced, 0.0)
        np.fill_diagonal(reduced, -reduced.sum(axis=1))
    return reduced


def _spectrum(matrix, xyz):
    check_operator(matrix, xyz)
    return validate_spectrum(
        *diagonalize_rust(matrix),
        expected_zero_modes=1 if xyz is None else 6,
        model="mutation cycle",
    )


def _response(matrix, reporters, xyz):
    """Invert only certified positive modes. Scatter back to original reporters."""
    from .. import _rust

    values, vectors = _spectrum(matrix, xyz)
    measured = reporters >= 0
    dim, start = (1, 1) if xyz is None else (3, 6)
    rows = coordinates_axis(reporters[measured], dim)
    factors = vectors[rows, start:] / np.sqrt(values[start:])
    traces = _rust.covariance_traces(factors, dim)
    diagonal = traces.diagonal()
    response = np.maximum(0.0, diagonal[:, None] + diagonal - 2 * traces)
    if not np.isfinite(response).all():
        _invalid("nonfinite relative fluctuations after inversion")
    padded = np.full((len(reporters), len(reporters)), np.nan)
    padded[np.ix_(measured, measured)] = response
    return padded


def _prediction(matrix, axis, xyz, *, raw):
    """Withhold a failed counterfactual without losing the native measurements."""
    if matrix is None:
        return "incomplete_map", None, None
    try:
        if raw:
            # Sum the single changes as physical springs. No negative spring
            # is permitted even if the full operator would remain stable.
            if np.any(np.triu(matrix, 1) > 0):
                return "negative_spring", None, None
            count = len(axis.retained["reference"])
            has_environment = count != len(matrix)
            matrix = _hessian(matrix, xyz)
            if has_environment:
                # A detached environmental component could disappear on reduction.
                _spectrum(matrix, xyz)
                matrix = _relax(matrix, count, 1 if xyz is None else 3)
            if xyz is not None:
                xyz = xyz[:count]
        response = _response(matrix, axis.reporters, xyz)
    except DegenerateNetworkError:
        return "extra_zero_modes", None, None
    except InvalidSpectrumError:
        return "invalid_spectrum", None, None
    return "available", matrix, response


def additive(values):
    """Predict the double from changes relative to the same reference."""
    return values["single_a"] + values["single_b"] - values["reference"]


def analyze(networks, axis, measured, xyz=None):
    """Relax each actual graph, then form the two distinct predictions."""
    operators = {}
    raw = None
    n = len(axis.retained["reference"])
    receptor = None if xyz is None else xyz[:n]
    # Visit the reference before the singles, independent of dictionary order.
    for name in _STATES:
        graph = networks[name]
        try:
            matrix = _operator(graph, axis.retained[name], axis.eliminated[name])
            if axis.complete:
                if name == "reference":
                    baseline = matrix
                elif name == "single_a":
                    raw = matrix.copy()
                elif name == "single_b":
                    # Add the singles first, so their exchange cannot change
                    # the sign of a spring at the cancellation boundary.
                    raw += matrix
                    raw -= baseline
                    np.fill_diagonal(raw, 0.0)
                    np.fill_diagonal(raw, -raw.sum(axis=1))
            reduced = _relax(_hessian(matrix, xyz), n, 1 if xyz is None else 3)
            rebuilt = _response(reduced, axis.reporters, receptor)
            observed = measured[name]
            present = axis.reporters >= 0
            common = np.ix_(present, present)
            if not np.allclose(
                observed[common], rebuilt[common], rtol=1e-7, atol=1e-10
            ):
                _invalid("reduced and archived full-mode pair fluctuations disagree")
            operators[name] = reduced
        except (DegenerateNetworkError, InvalidSpectrumError) as exc:
            exc.add_note(f"Mutation cycle preparation: {name}")
            raise
    spring_status, relaxed, spring_prediction = _prediction(raw, axis, xyz, raw=True)
    operator_status, _, operator_prediction = _prediction(
        additive(operators), axis, receptor, raw=False
    )
    return dict(
        operators=operators,
        relaxed_additive_operator=relaxed,
        spring_prediction=spring_prediction,
        operator_prediction=operator_prediction,
        spring_status=spring_status,
        operator_status=operator_status,
    )
