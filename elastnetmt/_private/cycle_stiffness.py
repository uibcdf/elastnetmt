"""Static GNM reduction and additive predictions for a mapped mutation cycle."""

from dataclasses import dataclass

import numpy as np

from ..partner_mutation_cycle import _STATES
from .arguments import invalid
from .engines import build_edge_operator, diagonalize_rust
from .smonitor import DegenerateNetworkError, InvalidSpectrumError
from .spectral import validate_spectrum


@dataclass(frozen=True)
class Graph:
    atoms: np.ndarray
    edges: np.ndarray
    weights: np.ndarray


def graphs(cycle, context):
    """Recover native atom identities and weights from the recorded graphs."""
    results = {}
    for name in _STATES:
        role = "reference" if name == "reference" else "variant"
        pair = cycle.single_a if name == "reference" else getattr(cycle, name)
        graph = getattr(pair, context)
        metadata = getattr(graph, role + "_metadata")
        if (
            metadata["type"] != "GaussianNetworkModel"
            or metadata["spectrum"] != "complete"
        ):
            invalid("cycle", "a GNM cycle with all positive modes in all eight graphs")
        results[name] = Graph(
            np.asarray(metadata["node_map"]["atom_index"], dtype=np.int64),
            getattr(graph, role + "_edges"),
            getattr(graph, role + "_weights"),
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


def _invalid(reason):
    raise InvalidSpectrumError(extra={"model": "GNM mutation cycle", "reason": reason})


def check_operator(matrix):
    """Check the translational null vector, not just the number of zeros."""
    scale = np.max(np.abs(matrix))
    tol = 64 * np.finfo(float).eps * len(matrix) * scale
    if (
        not np.isfinite(matrix).all()
        or np.max(np.abs(matrix - matrix.T)) > tol
        or np.max(np.abs(matrix.sum(axis=1))) > tol
    ):
        _invalid("expected a finite symmetric operator with zero row sums")


def _relax(matrix, count):
    """Use the same dense Schur kernel and scalar null mode as model.reduce."""
    from .. import _rust

    if count == len(matrix):
        return matrix
    try:
        reduced, _ = _rust.relax(matrix, np.arange(count, dtype=np.int64), False)
    except ValueError as exc:
        _invalid(str(exc))
    np.fill_diagonal(reduced, 0.0)
    np.fill_diagonal(reduced, -reduced.sum(axis=1))
    return reduced


def _spectrum(matrix):
    check_operator(matrix)
    return validate_spectrum(
        *diagonalize_rust(matrix), expected_zero_modes=1, model="GNM mutation cycle"
    )


def _response(matrix, reporters):
    """Invert only certified positive modes. Scatter back to original reporters."""
    from .. import _rust

    values, vectors = _spectrum(matrix)
    measured = reporters >= 0
    factors = vectors[reporters[measured], 1:] / np.sqrt(values[1:])
    traces = _rust.covariance_traces(factors, 1)
    diagonal = traces.diagonal()
    response = np.maximum(0.0, diagonal[:, None] + diagonal - 2 * traces)
    if not np.isfinite(response).all():
        _invalid("nonfinite relative fluctuations after inversion")
    padded = np.full((len(reporters), len(reporters)), np.nan)
    padded[np.ix_(measured, measured)] = response
    return padded


def _prediction(matrix, axis, *, raw):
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
            if count != len(matrix):
                # A detached environmental component could disappear on reduction.
                _spectrum(matrix)
                matrix = _relax(matrix, count)
        response = _response(matrix, axis.reporters)
    except DegenerateNetworkError:
        return "extra_zero_modes", None, None
    except InvalidSpectrumError:
        return "invalid_spectrum", None, None
    return "available", matrix, response


def additive(values):
    """Predict the double from changes relative to the same reference."""
    return values["single_a"] + values["single_b"] - values["reference"]


def analyze(networks, axis, measured):
    """Relax each actual graph, then form the two distinct predictions."""
    operators = {}
    raw = None
    n = len(axis.retained["reference"])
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
            reduced = _relax(matrix, n)
            rebuilt = _response(reduced, axis.reporters)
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
    spring_status, relaxed, spring_prediction = _prediction(raw, axis, raw=True)
    operator_status, _, operator_prediction = _prediction(
        additive(operators), axis, raw=False
    )
    return dict(
        operators=operators,
        relaxed_additive_operator=relaxed,
        spring_prediction=spring_prediction,
        operator_prediction=operator_prediction,
        spring_status=spring_status,
        operator_status=operator_status,
    )
