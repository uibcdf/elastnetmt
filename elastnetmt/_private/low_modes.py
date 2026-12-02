"""Positive-mode windows from the dense and sparse Rust eigensolvers."""

from contextlib import contextmanager
from copy import deepcopy
from dataclasses import dataclass
from weakref import ref

import numpy as np

from elastnetmt._private.arguments import invalid
from elastnetmt._private.network_analysis import NetworkAnalysis
from elastnetmt._private.smonitor import DegenerateNetworkError, InvalidSpectrumError

SPARSE_SOLVER_NAMES = {
    "shift-invert": "Faer sparse shift-invert",
    "lanczos": "Rust unshifted Lanczos",
    "schur-shift-invert": "Rust sparse Schur shift-invert",
}


def sparse_solver_citations(solver, ordering, environment_solver=None):
    methods = (
        ["thick_restart_lanczos", "amd"]
        if solver == "lanczos"
        else ["subspace_iteration", "shift_invert", "amd"]
    )
    if ordering == "geometric_nested_dissection":
        methods.append("nested_dissection")
    if solver == "schur-shift-invert":
        methods.append("schur_inertia")
    if environment_solver == "positive-eigenspace":
        methods.append("generalized_schur")
    return methods


@dataclass(frozen=True)
class SparseDiagnostics:
    """Numerical evidence for the returned low-frequency subspace."""

    iterations: int
    inverse_applications: int
    max_iterations: int
    tolerance: float
    residuals: np.ndarray
    operator_bound: float
    null_tolerance: float
    separator: float
    shift: float
    factor_entries: int
    factor_ordering: str = "amd"
    operator_applications: int = 0
    environment_solver: str | None = None
    environment_nullity: int | None = None


class _ModeWindow(NetworkAnalysis):
    """Analyze retained positive modes independently of model updates."""

    def __init__(self, model, values, vectors, nullity, solver, *, axis=None):
        self.molecular_system = model.molecular_system
        self._input_syntax = model._input_syntax
        self._input_structure_index = model._input_structure_index
        self._components = model._components
        self._source_network = model._network if axis is None else None
        atoms = model.atom_indices if axis is None else model.atom_indices[axis]
        if np.array_equal(model.atom_indices, model._network.atom_indices):
            network_axis = axis
        else:
            parent = {atom: i for i, atom in enumerate(model._network.atom_indices)}
            network_axis = np.asarray([parent[atom] for atom in atoms])
        self._network = (
            model._network
            if network_axis is None
            else model._network.subset(network_axis)[0]
        )
        self._internal_scale_mixed = model._method_has_normalized_internal_terms()
        self.spring = model.spring
        self.atom_indices = _frozen(self._network.atom_indices.copy())
        self.n_nodes = len(self.atom_indices)
        self._eigenvalues = _frozen(values)
        self._eigenvectors = _frozen(vectors)
        self.n_zero_modes = nullity
        self.n_available_modes = self.n_nodes * self._components - self.n_zero_modes
        self._model_name = type(model).__name__
        self._methods = tuple(model._citations())
        self.solver_used = solver

    def _citations(self):
        return self._methods

    def _solve(self):
        """The eigenpairs are already available on construction."""

    def _model_metadata(self):
        return {**super()._model_metadata(), "type": self._model_name}

    def _spectrum_metadata(self):
        complete = len(self._eigenvalues) == self.n_available_modes
        return {"spectrum": "complete" if complete else "partial"}


class LowModeSpectrum(_ModeWindow):
    """Reusable subspace of the lowest positive modes on a model's node axis.

    Its analyses use this partial spectrum. The default n_modes="all" uses
    every retained mode, and total_modes reports the original positive count.
    For a full-spectrum response use the source model, or call
    ``model.reduce(nodes)`` for the complete spectrum of a relaxed subset.
    """

    solver_used = SPARSE_SOLVER_NAMES["shift-invert"]

    def __init__(self, model, result, tolerance, max_iterations, *, axis=None):
        self._source_model = ref(model)
        self._full_node_axis = axis is None
        self._method = result["solver"]
        super().__init__(
            model,
            result["eigenvalues"],
            result["vectors"],
            result["nullity"],
            SPARSE_SOLVER_NAMES[self._method],
            axis=axis,
        )
        self.diagnostics = SparseDiagnostics(
            iterations=result["iterations"],
            inverse_applications=result["inverse_applications"],
            max_iterations=max_iterations,
            tolerance=tolerance,
            residuals=_frozen(result["residuals"]),
            operator_bound=result["operator_bound"],
            null_tolerance=result["null_tolerance"],
            separator=result["separator"],
            shift=result["shift"],
            factor_entries=result["factor_entries"],
            factor_ordering=result["ordering"],
            operator_applications=result["operator_applications"],
            environment_solver=result.get("environment_solver"),
            environment_nullity=result.get("environment_nullity"),
        )
        operation = "get_low_modes" if axis is None else "get_relaxed_modes"
        self.attribution = self._credit(operation)

    def _solver_citations(self):
        return sparse_solver_citations(
            self._method,
            self.diagnostics.factor_ordering,
            self.diagnostics.environment_solver,
        )

    def _citations(self):
        return [*super()._citations(), *self._solver_citations()]

    def _spectrum_metadata(self):
        diagnostics = self.diagnostics
        return {
            "spectrum": "partial",
            "iterations": diagnostics.iterations,
            "inverse_applications": diagnostics.inverse_applications,
            "operator_applications": diagnostics.operator_applications,
            "max_iterations": diagnostics.max_iterations,
            "tolerance": diagnostics.tolerance,
            "residuals": diagnostics.residuals.tolist(),
            "operator_bound": diagnostics.operator_bound,
            "null_tolerance": diagnostics.null_tolerance,
            "separator": diagnostics.separator,
            "shift": diagnostics.shift,
            "factor_entries": diagnostics.factor_entries,
            "factor_ordering": diagnostics.factor_ordering,
            **(
                {
                    "environment_solver": diagnostics.environment_solver,
                    "environment_nullity": diagnostics.environment_nullity,
                }
                if diagnostics.environment_solver is not None
                else {}
            ),
        }

    def get_eigenvalues(self):
        """Return positive eigenvalues in ascending order."""
        return self._eigenvalues

    def get_modes(self):
        """Return positive modes as rows, with ANM's Cartesian components."""
        modes = self._eigenvectors.T
        return modes.reshape(-1, self.n_nodes, 3) if self._components == 3 else modes

    def get_force_constant_matrix(self):
        """Require the originating network to assemble its full operator."""
        invalid(
            "model", "the originating network for force constants or Schur reduction"
        )


def _frozen(array):
    array.flags.writeable = False
    return array


class _DenseModeSpectrum(LowModeSpectrum):
    """A positive-mode window taken from a complete cached eigendecomposition."""

    diagnostics = None

    def __init__(self, model, count):
        model._solve()
        positive = np.flatnonzero(model._eigenvalues > 0)
        if count > len(positive):
            invalid("n_modes", f"at most {len(positive)} positive modes")
        if count < len(positive) and np.isclose(
            model._eigenvalues[positive[count - 1]],
            model._eigenvalues[positive[count]],
            rtol=1e-8,
            atol=0,
        ):
            invalid(
                "n_modes",
                "a window containing the whole terminal eigenvalue cluster, or the complete spectrum",
            )
        selected = positive[:count]
        self._source_model = ref(model)
        self._full_node_axis = True
        self._method = "dense"
        _ModeWindow.__init__(
            self,
            model,
            model._eigenvalues[selected],
            model._eigenvectors[:, selected],
            int(np.count_nonzero(model._eigenvalues == 0)),
            getattr(model, "solver_used", "Faer"),
        )
        self.n_available_modes = len(positive)
        self._source_metadata = model._model_metadata()
        self.attribution = self._credit("solve_modes")

    def _solver_citations(self):
        return ()

    def _spectrum_metadata(self):
        return {**_ModeWindow._spectrum_metadata(self), "source_spectrum": "complete"}

    def _model_metadata(self):
        return {**deepcopy(self._source_metadata), **self._spectrum_metadata()}


@contextmanager
def _sparse_errors(model):
    from elastnetmt import _rust

    try:
        yield _rust
    except _rust.SparseNullityError as exc:
        actual, expected, zero_tolerance = exc.args
        if actual > expected:
            raise DegenerateNetworkError(
                extra={
                    "model": type(model).__name__,
                    "n_zero_modes": actual,
                    "expected_zero_modes": expected,
                    "tolerance": zero_tolerance,
                }
            ) from exc
        raise InvalidSpectrumError(
            extra={
                "model": type(model).__name__,
                "reason": f"found {actual} numerical null modes, expected {expected}",
            }
        ) from exc
    except ValueError as exc:
        raise InvalidSpectrumError(
            extra={"model": type(model).__name__, "reason": str(exc)}
        ) from exc


def _check_sparse_source(model):
    from elastnetmt.model import AnisotropicNetworkModel, GaussianNetworkModel

    if type(model) not in (GaussianNetworkModel, AnisotropicNetworkModel):
        invalid(
            "model", "a central-spring GaussianNetworkModel or AnisotropicNetworkModel"
        )
    if isinstance(model.cutoff, str) and model.cutoff == "all":
        invalid("cutoff", "a finite cutoff for sparse modes")


def _minimum_nullity(components, periodic):
    return (3 if periodic else 6) if components == 3 else 1


def validate_sparse_window(model, n_modes):
    _check_sparse_source(model)
    expected_nullity = _minimum_nullity(model._components, model._network.periodic)
    if n_modes == "all":
        invalid("n_modes", "a positive number of modes for a partial solve")
    if n_modes >= model.n_nodes * model._components - expected_nullity:
        invalid("n_modes", "fewer modes than the positive spectrum")
    return expected_nullity


def sparse_eigenpairs(
    model,
    n_modes,
    tolerance,
    max_iterations,
    *,
    edges=None,
    weights=None,
    solver="shift-invert",
):
    expected_nullity = validate_sparse_window(model, n_modes)
    directional = model._components == 3
    periodic = directional and model._network.periodic
    coordinates = (
        model._network.coordinates
        if edges is None and weights is None and not model._network.periodic
        else None
    )
    with _sparse_errors(model) as native:
        return native.sparse_low_modes(
            model.n_nodes,
            model._network.edges if edges is None else edges,
            model._network.edge_vectors if directional else None,
            model._weights if weights is None else weights,
            model._components,
            n_modes,
            expected_nullity,
            periodic,
            tolerance,
            max_iterations,
            coordinates,
            solver == "lanczos",
        )


def solve_low_modes(
    model, n_modes, tolerance, max_iterations, *, solver="shift-invert"
):
    result = sparse_eigenpairs(model, n_modes, tolerance, max_iterations, solver=solver)
    return LowModeSpectrum(model, result, tolerance, max_iterations)


def solve_relaxed_model_modes(model, nodes, n_modes, tolerance, max_iterations):
    _check_sparse_source(model)
    axis = model._axis(nodes)
    if len(axis) == model.n_nodes:
        invalid("nodes", "a proper subset of nodes with an environment to relax")
    minimum = _minimum_nullity(model._components, model._network.periodic)
    if n_modes == "all" or n_modes >= len(axis) * model._components - minimum:
        invalid("n_modes", "a partial window of the retained positive spectrum")
    return solve_schur_modes(
        model,
        (model._network, model._weights, axis),
        n_modes,
        tolerance,
        max_iterations,
        axis=axis,
    )


def solve_schur_modes(
    model, augmentation, n_modes, tolerance, max_iterations, *, axis=None
):
    """Solve the relaxed spectrum from augmented springs in retained order."""
    prepared, weights, retained = augmentation
    with _sparse_errors(model) as native:
        result = native.sparse_schur_modes(
            len(prepared.atom_indices),
            prepared.edges,
            weights,
            np.asarray(retained, dtype=np.int64),
            n_modes,
            tolerance,
            max_iterations,
            prepared.edge_vectors,
            prepared.periodic,
        )
    return LowModeSpectrum(model, result, tolerance, max_iterations, axis=axis)
