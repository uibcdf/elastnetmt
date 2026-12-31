"""Common analysis on model and reduced-network node axes."""

import hashlib
import json
from copy import copy, deepcopy
from dataclasses import dataclass, field
from pathlib import Path

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from smonitor import signal

from .._ackredit import _without_tracking, record
from .._pyunitwizard import puw
from ..springs import (
    HinsenSpring,
    InversePowerSpring,
    MultiscaleSpring,
    SequenceSpring,
    scalar,
)
from .arguments import invalid, normalized_force_array
from .contacts import minimum_image_vectors
from .engines import diagonalize_rust, select_engine
from .smonitor import DegenerateNetworkError, InvalidSpectrumError
from .spectral import positive_mode_window, validate_spectrum


def positions(value, name):
    """Digest positions while leaving source-aware checks to the model."""
    if value is None or isinstance(value, str):
        return value
    axis = np.asarray(value)
    if axis.ndim == 0:
        axis = axis.reshape(1)
    if axis.ndim != 1 or axis.dtype.kind not in "iu":
        invalid(name, "a selection string or a one-dimensional integer axis")
    return np.ascontiguousarray(axis, dtype=np.int64)


def coordinates_axis(nodes, components):
    return (nodes[:, None] * components + np.arange(components)).ravel()


def divide(numerator, denominator):
    shape = np.broadcast_shapes(np.shape(numerator), np.shape(denominator))
    return np.divide(
        numerator,
        denominator,
        out=np.full(shape, np.nan),
        where=np.asarray(denominator) > 0,
    )


def _prs_profiles(matrix, sources, receivers):
    eligible = (sources[:, None] != receivers) & np.isfinite(matrix)
    values = np.where(eligible, matrix, 0.0)
    return (
        divide(values.sum(axis=1), eligible.sum(axis=1)),
        divide(values.sum(axis=0), eligible.sum(axis=0)),
    )


def cross_correlations(factors, components):
    """Normalize the trace of each node-pair covariance block."""
    from .. import _rust

    traces = _rust.covariance_traces(factors, components)
    scale = np.sqrt(np.clip(traces.diagonal(), 0, None))
    return divide(traces, scale[:, None] * scale)


def write_result_archive(path, metadata, **arrays):
    """Write a portable numerical result without replacing an existing file."""
    path = Path(path)
    payload = json.dumps(metadata, allow_nan=False)
    with path.open("xb") as stream:
        try:
            np.savez_compressed(stream, metadata=payload, **arrays)
        except BaseException:
            stream.close()
            path.unlink()
            raise


@dataclass(frozen=True)
class PerturbationResponse:
    """Source-by-receiver response with explicit atom and mode axes.

    raw contains mean squared displacements from unit isotropic forces.
    matrix divides each source row by its self-response when requested.
    Profiles exclude same-node entries and use the selected opposite axis.
    """

    raw: np.ndarray
    matrix: np.ndarray
    source_atoms: np.ndarray
    receiver_atoms: np.ndarray
    effectiveness: np.ndarray
    sensitivity: np.ndarray
    n_modes: int
    total_modes: int
    normalized: bool
    attribution: dict
    metadata: dict

    @property
    def raw_sensitivity(self):
        """Average raw response at each receiver over other selected sources."""
        if not self.normalized:
            return self.sensitivity
        return _prs_profiles(self.raw, self.source_atoms, self.receiver_atoms)[1]

    def _check_arrays(self):
        """Validate original atom identities, including noncontiguous selections."""
        from .archive import atom_axis, check_crystal_mapping

        source = atom_axis(self.source_atoms)
        receiver = atom_axis(self.receiver_atoms)
        shape = (len(source), len(receiver))
        if (
            self.raw.shape != shape
            or self.matrix.shape != shape
            or self.effectiveness.shape != (len(source),)
            or self.sensitivity.shape != (len(receiver),)
            or self.raw.dtype.kind not in "iuf"
            or not np.isfinite(self.raw).all()
            or np.any(self.raw < 0)
            or any(
                a.dtype.kind not in "iuf" or np.isinf(a).any()
                for a in (self.matrix, self.effectiveness, self.sensitivity)
            )
        ):
            invalid("path", "consistent PRS array axes and response values")
        if self.metadata.get("type") == "External displacement covariance":
            ids = self.metadata.get("original_atom_indices")
        elif "node_map" in self.metadata:
            node_map = self.metadata["node_map"]
            if not isinstance(node_map, dict):
                invalid("path", "a PRS node map with original atom indices")
            ids = node_map.get("atom_index")
        else:
            # Older responses may have only the two explicit atom axes.
            return
        universe = atom_axis(ids)
        check_crystal_mapping(self.metadata, universe)
        if not np.isin(source, universe).all() or not np.isin(receiver, universe).all():
            invalid(
                "path", "PRS source and receiver atoms belonging to the recorded model"
            )

    def save(self, path):
        """Write an independent NPZ result with explicit JSON flags and provenance."""
        self._check_arrays()
        write_result_archive(
            path,
            {
                "schema": "elastnetmt.prs@1",
                "normalized": self.normalized,
                "n_modes": self.n_modes,
                "total_modes": self.total_modes,
                "attribution": self.attribution,
                "model": self.metadata,
            },
            raw=self.raw,
            matrix=self.matrix,
            source_atoms=self.source_atoms,
            receiver_atoms=self.receiver_atoms,
            effectiveness=self.effectiveness,
            sensitivity=self.sensitivity,
        )

    @classmethod
    def load(cls, path):
        """Read stored arrays and original method metadata with pickle disabled."""
        from .archive import read_numeric_archive

        arrays, data = read_numeric_archive(
            path,
            "elastnetmt.prs@1",
            (
                "raw",
                "matrix",
                "source_atoms",
                "receiver_atoms",
                "effectiveness",
                "sensitivity",
            ),
        )
        if (
            not isinstance(data.get("normalized"), bool)
            or type(data.get("n_modes")) is not int
            or type(data.get("total_modes")) is not int
            or not 0 <= data["n_modes"] <= data["total_modes"]
            or not isinstance(data.get("model"), dict)
            or not isinstance(data.get("attribution"), dict)
        ):
            invalid("path", "consistent PRS result metadata")
        model = data["model"]
        if model.get("type") == "External displacement covariance" and (
            model.get("covariance_unit") != "nm**2"
            or model.get("raw_unit") != "nm**4"
            or model.get("response_unit")
            != ("dimensionless" if data["normalized"] else "nm**4")
        ):
            invalid("path", "the recorded squared and fourth-power displacement units")
        result = cls(
            **arrays,
            n_modes=data["n_modes"],
            total_modes=data["total_modes"],
            normalized=data["normalized"],
            attribution=data["attribution"],
            metadata=model,
        )
        result._check_arrays()
        return result

    @dep_digest("matplotlib")
    def plot(self, *, ax=None, cmap="viridis"):
        """Plot the source-by-receiver matrix and return its Matplotlib axes."""
        from matplotlib import pyplot as plt

        if ax is None:
            _, ax = plt.subplots()
        image = ax.imshow(
            self.matrix, aspect="auto", interpolation="nearest", cmap=cmap
        )
        ax.set(xlabel="Receiver axis position", ylabel="Source axis position")
        ax.figure.colorbar(
            image,
            ax=ax,
            label="Relative response" if self.normalized else "Mean squared response",
        )
        return ax

    def dfi(self):
        """Sum RMS responses over source nodes and normalize over receivers."""
        amplitude = np.sqrt(self.raw)
        totals = amplitude.sum(axis=0)
        record("dfi", ["PRS", "DFI"])
        return divide(totals, totals.sum())

    def dci(self, *, functional_atoms):
        """Ratio of mean RMS response to functional sources versus all sources.

        functional_atoms are source atom indices. The source axis defines the
        normalization universe and the receiver axis defines the output order.
        """
        selected = np.isin(self.source_atoms, np.atleast_1d(functional_atoms))
        if not selected.any() or not np.all(
            np.isin(functional_atoms, self.source_atoms)
        ):
            invalid("functional_atoms", "a nonempty subset of source atom indices")
        amplitude = np.sqrt(self.raw)
        record("dci", ["PRS", "DCI"])
        return divide(amplitude[selected].mean(axis=0), amplitude.mean(axis=0))


@dataclass(frozen=True)
class SubsystemResponse:
    """PRS on the same ordered sources and receivers under three environments."""

    retained_atoms: np.ndarray
    full: PerturbationResponse
    relaxed: PerturbationResponse
    isolated: PerturbationResponse
    attribution: dict
    fluctuations: dict[str, np.ndarray] = field(default_factory=dict)

    @property
    def responses(self):
        """Return the three individually portable responses by context."""
        return {"full": self.full, "relaxed": self.relaxed, "isolated": self.isolated}


@dataclass(frozen=True)
class ModeProjection:
    """Signed overlaps and physical modal amplitudes for mapped displacements."""

    amplitudes: object
    overlaps: np.ndarray
    atom_indices: np.ndarray
    n_modes: int
    total_modes: int
    attribution: dict


def coordinate_digest(coordinates):
    return hashlib.sha256(
        np.ascontiguousarray(coordinates, dtype="<f8").tobytes()
    ).hexdigest()


def checked_node_order(model):
    """Order nodes for MolSysMT lookup and check the prepared coordinate snapshot."""
    order = np.argsort(model.atom_indices)
    xyz = msm.get(
        model.molecular_system,
        selection=model.atom_indices[order],
        structure_indices=0,
        coordinates=True,
    )
    if not np.allclose(
        puw.get_value(xyz, to_unit="nm")[0],
        model._coordinates()[order],
        atol=1e-12,
        rtol=0,
    ):
        invalid("model", "an unchanged molecular structure on the prepared node axis")
    return order


class NetworkAnalysis:
    """Analysis shared by initialized GNM, ANM and derived networks."""

    _components = 1

    def _citations(self):
        methods = ["ANM" if self._components == 3 else "GNM"]
        if self._network.spring_context is not None:
            return [*methods, *self._network.spring_context.methods]
        spring = self._network.spring
        if isinstance(spring, InversePowerSpring):
            methods.append("power")
        if isinstance(spring, HinsenSpring):
            methods.append("hinsen_spring")
        if isinstance(spring, MultiscaleSpring):
            methods.append("multiscale_springs")
        if isinstance(spring, SequenceSpring):
            methods.append("sequence")
        return methods

    def _credit(self, operation, *methods):
        self.last_attribution = record(operation, [*self._citations(), *methods])
        return self.last_attribution

    def _axis(self, what, name="nodes"):
        if what is None:
            return np.arange(self.n_nodes, dtype=np.int64)
        if isinstance(what, str):
            selected = msm.select(
                self.molecular_system, selection=what, syntax=self._input_syntax
            )
            axis = np.flatnonzero(np.isin(self.atom_indices, selected))
        else:
            axis = positions(what, name)
        if (
            not len(axis)
            or np.any(axis < 0)
            or np.any(axis >= self.n_nodes)
            or len(set(axis)) != len(axis)
        ):
            invalid(name, "a nonempty selection of distinct model node positions")
        return axis

    @arg_digest()
    def select_mode_solver(self, n_modes, *, dense_memory_mib=256):
        """Choose dense or shift-invert from the prepared graph and requested window.

        The dense working estimate allows four square float64 arrays. The
        budget is for this estimate in MiB, separate from process memory.
        An already solved model reuses its spectrum.
        """
        from ..model import AnisotropicNetworkModel, GaussianNetworkModel
        from .low_modes import _ModeWindow

        budget = scalar(dense_memory_mib, "dense_memory_mib")
        if budget <= 0:
            invalid("dense_memory_mib", "a positive dense workspace budget in MiB")
        if isinstance(self, _ModeWindow):
            invalid("model", "the originating network for solver selection")
        if self._eigenvalues is not None:
            return "dense"
        dimension = self.n_nodes * self._components
        fits = 32 * dimension**2 <= budget * 2**20
        sparse = type(self) in (GaussianNetworkModel, AnisotropicNetworkModel) and not (
            isinstance(self.cutoff, str) and self.cutoff == "all"
        )
        nullity = (3 if self._network.periodic else 6) if self._components == 3 else 1
        partial = n_modes != "all" and n_modes < dimension - nullity
        if not (sparse and partial):
            if not fits:
                invalid(
                    "dense_memory_mib", "a budget covering the required dense spectrum"
                )
            return "dense"
        if not fits:
            return "shift-invert"
        degree = 2 * len(self._network.edges) / self.n_nodes
        if n_modes * 8 >= dimension or dimension < 256:
            return "dense"
        if (
            degree <= 4
            or dimension >= 2048
            or (self._components == 1 and dimension >= 1024 and degree <= 32)
        ):
            return "shift-invert"
        return "dense"

    @signal(tags=["enm", "spectral"])
    @arg_digest()
    def solve_modes(self, n_modes="all", *, dense_memory_mib=256):
        """Solve a complete spectrum or return the requested positive-mode window.

        Integer requests give the same window semantics for every solver.
        Dense solves cache the complete basis on the original model. A request
        for all modes returns that model. Call get_low_modes directly to
        require a specific sparse algorithm.
        """
        from .low_modes import _DenseModeSpectrum

        if (
            self.select_mode_solver(n_modes, dense_memory_mib=dense_memory_mib)
            == "shift-invert"
        ):
            return self.get_low_modes(n_modes)
        if n_modes != "all":
            return _DenseModeSpectrum(self, n_modes)
        self._solve()
        return self

    @signal(tags=["enm", "sparse", "spectral"])
    @arg_digest()
    def get_low_modes(
        self,
        n_modes,
        *,
        eigen_tolerance=1e-8,
        max_iterations=100,
        solver="shift-invert",
    ):
        """Calculate the lowest positive modes of a finite-cutoff GNM or ANM.

        The sparse solve verifies nullity and the boundary of the returned
        subspace by inertia, and tests Ritz residuals on the original operator.
        The tolerance is relative to each eigenvalue, with a floating-point
        floor. A requested window must contain its whole terminal cluster.
        The original network keeps its full-spectrum analysis semantics.

        Select ``solver="lanczos"`` for unshifted Lanczos with analytic rigid
        deflation. It needs a complete rigid null space and certifies its
        result with the same inertia checks. ``max_iterations`` bounds
        inverse block applications for shift-invert and restart rounds for
        Lanczos. Both report their original-operator application counts.
        """
        from .low_modes import solve_low_modes

        return solve_low_modes(
            self, n_modes, eigen_tolerance, max_iterations, solver=solver
        )

    def _spectral_factors(self, n_modes="all", *, allow_split=False):
        self._solve()
        indices, total = positive_mode_window(
            self._eigenvalues, n_modes, allow_split=allow_split
        )
        values = self._eigenvalues[indices]
        vectors = self._eigenvectors[:, indices]
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            factors = vectors / np.sqrt(values)
        if (
            not np.isfinite(factors).all()
            or not np.isfinite(np.reciprocal(np.sqrt(values))).all()
        ):
            raise InvalidSpectrumError(
                extra={
                    "model": "ENM",
                    "reason": "spectral inverse exceeds the numerical range",
                }
            )
        return factors, getattr(self, "n_available_modes", total)

    def _coordinates(self):
        return self._network.coordinates

    def node_map(self):
        """Return ordered node identities from the public MolSysMT source axis."""
        labels = msm.get(
            self.molecular_system,
            element="atom",
            selection=self.atom_indices,
            atom_name=True,
            chain_id=True,
            group_id=True,
            group_index=True,
            output_type="dictionary",
        )
        return {"atom_index": self.atom_indices.copy(), **labels}

    def _spectrum_metadata(self):
        metadata = {"spectrum": "complete"}
        if getattr(self, "engine_used", None) is not None:
            metadata["engine_requested"] = self._solved_engine
            # GPU selection changes the eigensolver. The base matrix is built on CPU.
            metadata["assembly_engine"] = (
                "vectorized" if self.engine_used == "gpu" else self.engine_used
            )
        return metadata

    def _portable_node_map(self):
        identifiers = {}
        for key, values in self.node_map().items():
            if values is None:
                identifiers[key] = None
            else:
                identifiers[key] = [
                    None
                    if isinstance(value, float) and not np.isfinite(value)
                    else value
                    for value in np.asarray(values).tolist()
                ]
        return identifiers

    def _model_metadata(self):
        cutoff = self._network.cutoff
        states = msm.get(
            self.molecular_system,
            structure_indices=0,
            structure_chemical_state_index=True,
        )
        if isinstance(cutoff, str):
            cutoff = {"kind": "all_pairs"}
        else:
            cutoff = {"value": float(puw.get_value(cutoff, to_unit="nm")), "unit": "nm"}
        return {
            "type": type(self).__name__,
            "source_frame": self._input_structure_index,
            "source_chemical_state_index": int(states[0])
            if states is not None and isinstance(states[0], (int, np.integer))
            else None,
            "boundary": "periodic" if self._network.periodic else "isolated",
            "cutoff": cutoff,
            "spring": self.spring_parameters,
            "solver": getattr(self, "solver_used", "Faer"),
            "n_zero_modes": getattr(
                self, "n_zero_modes", int(np.count_nonzero(self._eigenvalues == 0))
            ),
            **self._spectrum_metadata(),
            "node_map": self._portable_node_map(),
            "coordinate_digest_nm": coordinate_digest(self._coordinates()),
            "units": "normalized spring units",
        }

    @property
    def spring_parameters(self):
        """Return detached spring parameters for the prepared source network."""
        if self._network.spring_context is not None:
            return deepcopy(self._network.spring_context.parameters)
        spring = self._network.spring
        if isinstance(spring, (HinsenSpring, MultiscaleSpring)):
            return spring.parameters()
        if isinstance(spring, InversePowerSpring):
            return {
                "kind": "inverse_power",
                "exponent": spring.exponent,
                "reference_distance": {
                    "value": float(
                        puw.get_value(
                            puw.quantity(spring.reference_distance), to_unit="nm"
                        )
                    ),
                    "unit": "nm",
                },
                "scale": spring.scale,
            }
        if isinstance(spring, SequenceSpring):
            return {
                "kind": "peptide_path",
                "short_range_factor": float(spring.short_range_factor),
                "max_separation": int(spring.max_separation),
                "base_scale": float(spring.base_scale),
            }
        if callable(spring):
            return {
                "kind": "callable",
                "name": getattr(spring, "__qualname__", type(spring).__name__),
            }
        return {"kind": "uniform", "weight": scalar(spring, "spring")}

    def get_force_constant_matrix(self):
        """Return an independent matrix in node-major order and model units."""
        matrix = self.hessian_matrix if self._components == 3 else self.kirchhoff_matrix
        if matrix is None:
            result = self._assemble_operator(select_engine(self.engine))
        else:
            result = matrix.copy()
        self._credit("get_force_constant_matrix")
        return result

    @arg_digest()
    def thermal_covariance(
        self, temperature, spring_constant, nodes=None, *, receivers=None, n_modes="all"
    ):
        """Scale a normalized covariance by RT/k, returning a quantity in nm².

        temperature is an absolute thermodynamic temperature. spring_constant
        is the physical stiffness represented by a unit edge weight, with
        dimensions of molar energy per squared length.
        """
        try:
            kelvin = float(puw.get_value(puw.quantity(temperature), to_unit="K"))
            stiffness = float(
                puw.get_value(puw.quantity(spring_constant), to_unit="kJ/(mol*nm**2)")
            )
        except (TypeError, ValueError) as exc:
            invalid(
                "temperature/spring_constant",
                f"scalar quantities in convertible units ({type(exc).__name__})",
            )
        if not np.isfinite([kelvin, stiffness]).all() or kelvin <= 0 or stiffness <= 0:
            invalid(
                "temperature/spring_constant",
                "finite positive thermodynamic quantities",
            )
        self._require_stiffness_scale()
        lhs = self._axis(nodes)
        rhs = lhs if receivers is None else self._axis(receivers, "receivers")
        covariance = self._covariance(lhs, rhs, n_modes)
        self._credit("thermal_covariance")
        return puw.quantity(
            covariance * (0.00831446261815324 * kelvin / stiffness), "nm**2"
        )

    def _method_has_normalized_internal_terms(self):
        return getattr(self, "_internal_scale_mixed", False)

    def _require_stiffness_scale(self):
        if self._method_has_normalized_internal_terms():
            invalid("model", "a common physical stiffness scale for all harmonic terms")

    def _covariance(self, lhs, rhs, n_modes):
        from .. import _rust

        factors, _ = self._spectral_factors(n_modes)
        left = coordinates_axis(lhs, self._components)
        right = coordinates_axis(rhs, self._components)
        return _rust.covariance(factors[left], factors[right])

    @signal(tags=["enm", "spectral"])
    @arg_digest()
    def get_covariance(self, nodes=None, *, receivers=None, n_modes="all"):
        """Return a dimensionless pseudoinverse block using positive modes.

        The default uses the full positive spectrum. A truncated window must
        include the entire final eigenvalue cluster. Selections can be MolSysMT expressions or zero-based
        positions. ANM blocks use node-major x, y, z order.
        """
        lhs = self._axis(nodes)
        rhs = lhs if receivers is None else self._axis(receivers, "receivers")
        result = self._covariance(lhs, rhs, n_modes)
        self._credit("get_covariance")
        return result

    @arg_digest()
    def get_fluctuations(self, nodes=None, *, n_modes="all"):
        """Return mean-square fluctuations in model units, summing ANM axes."""
        axis = self._axis(nodes)
        factors, _ = self._spectral_factors(n_modes)
        subset = factors[coordinates_axis(axis, self._components)]
        values = (
            np.sum(subset**2, axis=1).reshape(len(axis), self._components).sum(axis=1)
        )
        self._credit("get_fluctuations")
        return values

    @arg_digest()
    def get_cross_correlations(self, nodes=None, *, n_modes="all"):
        """Return normalized traces of Cartesian covariance blocks."""
        axis = self._axis(nodes)
        factors, _ = self._spectral_factors(n_modes)
        local = factors[coordinates_axis(axis, self._components)]
        correlation = cross_correlations(local, self._components)
        self._credit("get_cross_correlations")
        return correlation

    @arg_digest()
    def get_relative_fluctuations(self, nodes=None, *, n_modes="all"):
        """Return mean-square relative displacements for all selected pairs."""
        from .. import _rust

        axis = self._axis(nodes)
        factors, _ = self._spectral_factors(n_modes)
        traces = _rust.covariance_traces(
            factors[coordinates_axis(axis, self._components)], self._components
        )
        diagonal = traces.diagonal()
        self._credit("get_relative_fluctuations")
        return np.maximum(0, diagonal[:, None] + diagonal - 2 * traces)

    @signal(tags=["enm", "response"])
    @arg_digest()
    def perturbation_response(
        self, sources=None, receivers=None, *, n_modes="all", normalize=True
    ):
        """Scan isotropic unit forces with an exact mean-square block contraction.

        ANM averages over three Cartesian basis forces. GNM uses a scalar force.
        A mode count that splits an eigenvalue cluster raises ArgumentError.
        Rows are sources and columns are receivers. Zero self-response or
        an empty off-diagonal average is reported as NaN.
        Rust contracts bounded covariance tiles from the selected spectral
        factors and returns the node-by-node response.
        """
        from .. import _rust

        source = self._axis(sources, "sources")
        receiver = self._axis(receivers, "receivers")
        components = self._components
        factors, total = self._spectral_factors(n_modes)
        left = factors[coordinates_axis(source, components)]
        right = factors[coordinates_axis(receiver, components)]
        raw, self_response = _rust.prs_blocks(left, right, components)
        matrix = divide(raw, self_response[:, None]) if normalize else raw.copy()
        effectiveness, sensitivity = _prs_profiles(matrix, source, receiver)
        metadata = self._model_metadata()
        if factors.shape[1] < total:
            metadata["spectrum"] = "partial"
        return PerturbationResponse(
            raw,
            matrix,
            self.atom_indices[source],
            self.atom_indices[receiver],
            effectiveness,
            sensitivity,
            factors.shape[1],
            total,
            normalize,
            self._credit("perturbation_response", "PRS"),
            metadata,
        )

    @arg_digest()
    def respond_to_force(self, forces, sources=None, *, receivers=None, n_modes="all"):
        """Apply the spectral inverse to forces expressed in normalized spring units.

        Supply plain numbers in a vector for GNM or an (n_sources, 3) array
        for ANM. Quantities carrying physical units raise ArgumentError.
        Contributions from multiple sources are superposed in the same solve.
        """
        source = self._axis(sources, "sources")
        receiver = self._axis(receivers, "receivers")
        values = self._force_values(forces, source)
        result, _, _ = self._force_response(values, source, receiver, n_modes)
        self._credit("respond_to_force", "PRS")
        return result

    def _force_values(self, forces, source):
        components = self._components
        shape = (len(source),) if components == 1 else (len(source), components)
        requirement = f"finite real normalized forces with shape {shape}"
        values = normalized_force_array(forces)
        if values.shape != shape:
            invalid("forces", requirement)
        return values

    def _force_response(self, values, source, receiver, n_modes):
        from .. import _rust

        components = self._components
        full = np.zeros((self.n_nodes * components, 1))
        full[coordinates_axis(source, components), 0] = values.ravel()
        factors, total = self._spectral_factors(n_modes)
        result = _rust.force_response(factors, full)[
            coordinates_axis(receiver, components), 0
        ]
        result = result if components == 1 else result.reshape(-1, components)
        return result, factors.shape[1], total

    @arg_digest()
    def get_distance_fluctuations(self, pairs, *, n_modes="all"):
        """Return ANM variance along the reference direction of each given pair."""
        result = self._distance_fluctuations(pairs, n_modes)
        self._credit("get_distance_fluctuations")
        return result

    def _distance_fluctuations(self, pairs, n_modes, *, factors=None):
        if factors is None:
            factors, _ = self._spectral_factors(n_modes)
        return np.sum(self._distance_projections(pairs, factors) ** 2, axis=1)

    def _distance_projections(self, pairs, factors):
        if self._components != 3:
            invalid("model", "a directional ANM for projected distance fluctuations")
        pair_axis = np.asarray(pairs)
        if (
            pair_axis.dtype.kind not in "iu"
            or pair_axis.ndim != 2
            or pair_axis.shape[1] != 2
        ):
            invalid("pairs", "an (n_pairs, 2) array of model node positions")
        if (
            np.any(pair_axis < 0)
            or np.any(pair_axis >= self.n_nodes)
            or np.any(pair_axis[:, 0] == pair_axis[:, 1])
        ):
            invalid("pairs", "distinct in-range endpoints of each pair")
        i, j = pair_axis.T
        xyz = self._coordinates()
        direction = xyz[j] - xyz[i]
        if self._network.periodic:
            direction = minimum_image_vectors(self.molecular_system, direction)
        norm = np.linalg.norm(direction, axis=1)
        if np.any(norm <= 0) or not np.isfinite(norm).all():
            invalid("pairs", "nonzero reference distances")
        direction /= norm[:, None]
        on_nodes = factors.reshape(self.n_nodes, 3, factors.shape[1])
        return np.einsum("pa,pam->pm", direction, on_nodes[j] - on_nodes[i])

    @arg_digest()
    def get_pair_stiffness(self, pairs, *, n_modes="all"):
        """Inverse compliance to equal and opposite forces along each ANM pair."""
        fluctuations = self._distance_fluctuations(pairs, n_modes)
        self._credit("get_pair_stiffness")
        return np.divide(
            1,
            fluctuations,
            out=np.full(len(fluctuations), np.inf),
            where=fluctuations > 0,
        )

    @arg_digest()
    def get_modal_pair_stiffness(self, pairs, *, n_modes="all"):
        """Amplitude-weighted Eyal–Bahar pair stiffness in normalized units.

        Weight each eigenvalue by the absolute longitudinal distance change
        of that thermally scaled mode. A pair with no contribution in the
        chosen window has an undefined value (NaN).
        """
        factors, _ = self._spectral_factors(n_modes)
        amplitudes = np.abs(self._distance_projections(pairs, factors))
        values = self._eigenvalues[self._eigenvalues > 0][: factors.shape[1]]
        denominator = amplitudes.sum(axis=1)
        self._credit("get_modal_pair_stiffness", "eyal_bahar_stiffness")
        return np.divide(
            amplitudes @ values,
            denominator,
            out=np.full(len(denominator), np.nan),
            where=denominator > 0,
        )

    @arg_digest()
    def get_collectivity(self, *, n_modes="all"):
        """Return normalized exponential entropy of each mode's node amplitudes."""
        factors, _ = self._spectral_factors(n_modes, allow_split=True)
        amplitude = np.sum(
            factors.reshape(self.n_nodes, self._components, factors.shape[1]) ** 2,
            axis=1,
        )
        probability = divide(amplitude, amplitude.sum(axis=0))
        entropy = np.zeros_like(probability)
        np.log(probability, out=entropy, where=probability > 0)
        self._credit("get_collectivity", "collectivity")
        return np.exp(-np.sum(probability * entropy, axis=0)) / self.n_nodes

    @arg_digest()
    def project_displacement(self, displacement, nodes=None, *, n_modes="all"):
        """Project one displacement or a series onto the selected model modes.

        Supply a length quantity in the model’s aligned Cartesian coordinates. ANM
        accepts (n_nodes, 3) and GNM (n_nodes,), with an optional leading
        series axis. The comparison uses positions on the supplied node axis.
        """
        from .. import _rust

        axis = self._axis(nodes)
        components = self._components
        node_shape = (len(axis),) if components == 1 else (len(axis), 3)
        quantity = puw.ensure_quantity(displacement, dimensionality={"[L]": 1})
        values = np.asarray(puw.get_value(quantity, to_unit="nm"), dtype=float)
        single = values.shape == node_shape
        if not single and (
            values.ndim != len(node_shape) + 1 or values.shape[1:] != node_shape
        ):
            invalid(
                "displacement", f"shape {node_shape} or a series with that node shape"
            )
        if not np.isfinite(values).all():
            invalid("displacement", "finite lengths")
        vectors = values.reshape((-1, len(axis) * components))
        self._solve()
        used, total = positive_mode_window(self._eigenvalues, n_modes, allow_split=True)
        modes = self._eigenvectors[coordinates_axis(axis, components), used].T
        projections = _rust.covariance(vectors, modes)
        overlaps = divide(
            projections,
            np.linalg.norm(vectors, axis=1)[:, None] * np.linalg.norm(modes, axis=1),
        )
        if single:
            projections, overlaps = projections[0], overlaps[0]
        return ModeProjection(
            puw.quantity(projections, "nm"),
            overlaps,
            self.atom_indices[axis],
            len(modes),
            getattr(self, "n_available_modes", total),
            self._credit("project_displacement"),
        )

    @signal(tags=["enm", "sparse", "reduction"])
    @arg_digest()
    def get_relaxed_modes(
        self,
        nodes,
        n_modes,
        *,
        eigen_tolerance=1e-8,
        max_iterations=100,
        skip_digestion=False,
    ):
        """Calculate certified low modes on an ordered GNM or ANM subset.

        Nodes are model positions or a MolSysMT selection. Discarded nodes
        relax statically. If their block has a numerical null space, its modes
        must be decoupled from the retained nodes. Rust then uses the positive
        environment eigenspace. The result reports both nullities, residuals
        and the terminal gap.
        The result supports fluctuations, covariance and responses on its
        retained node axis. The finite-cutoff network supplies the springs.
        """
        from .low_modes import solve_relaxed_model_modes

        return solve_relaxed_model_modes(
            self, nodes, n_modes, eigen_tolerance, max_iterations
        )

    def _isolated_subgraph(self, axis):
        isolated = copy(self)
        isolated._network, kept = self._network.subset(axis)
        isolated.atom_indices = isolated._network.atom_indices
        isolated.n_nodes = len(axis)
        isolated._weights = self._weights[kept]
        isolated._contact_matrix = None
        isolated._reset_spectral_results()
        return isolated

    @signal(tags=["enm", "response", "reduction"])
    @arg_digest()
    def compare_subsystem_response(
        self,
        nodes,
        sources=None,
        receivers=None,
        *,
        n_modes=10,
        normalize=True,
        eigen_tolerance=1e-8,
        max_iterations=100,
        skip_digestion=False,
    ):
        """Compare full, statically relaxed and isolated subsystem PRS.

        Use a finite-cutoff central-spring GNM or ANM with an isolated
        boundary. Nodes are model positions or a MolSysMT selection. Sources
        and receivers are positions within the ordered retained axis or
        MolSysMT selections on that axis. None selects every retained node.

        The full calculation projects the global modes on the chosen sites.
        The relaxed calculation eliminates the environment by static Schur
        complement. The isolated calculation keeps only springs whose two
        endpoints are retained, with their original weights and coordinates.
        Each calculation independently certifies the requested positive
        window. Each response carries its original atom indices and can be
        saved as a normal PRS archive. Fluctuations are mean-square
        displacements in model units, on the complete retained axis in each
        context, from the same modes used for PRS.
        """
        from .low_modes import validate_sparse_window

        validate_sparse_window(self, n_modes)
        if self._network.periodic:
            invalid("model", "an isolated molecular boundary for subsystem comparison")
        axis = self._axis(nodes)
        if len(axis) == self.n_nodes:
            invalid("nodes", "a proper subset of nodes with an environment")
        isolated = self._isolated_subgraph(axis)
        validate_sparse_window(isolated, n_modes)
        source = isolated._axis(sources, "sources")
        receiver = isolated._axis(receivers, "receivers")
        settings = {
            "eigen_tolerance": eigen_tolerance,
            "max_iterations": max_iterations,
        }
        windows = {}
        with _without_tracking():
            for context, solve, args in (
                ("full", self.get_low_modes, (n_modes,)),
                ("relaxed", self.get_relaxed_modes, (axis, n_modes)),
                ("isolated", isolated.get_low_modes, (n_modes,)),
            ):
                try:
                    windows[context] = solve(*args, **settings)
                except (DegenerateNetworkError, InvalidSpectrumError) as error:
                    error.add_note(f"Subsystem PRS context: {context}")
                    raise
        responses = {}
        fluctuations = {}
        for context, window in windows.items():
            response = window.perturbation_response(
                axis[source] if context == "full" else source,
                axis[receiver] if context == "full" else receiver,
                normalize=normalize,
            )
            response.metadata["response_context"] = context
            response.metadata["retained_atoms"] = isolated.atom_indices.tolist()
            responses[context] = response
            with _without_tracking():
                fluctuations[context] = window.get_fluctuations(
                    axis if context == "full" else None
                )
        methods = dict.fromkeys(
            method
            for window in windows.values()
            for method in window._solver_citations()
        )
        return SubsystemResponse(
            isolated.atom_indices,
            **responses,
            attribution=self._credit("compare_subsystem_response", "PRS", *methods),
            fluctuations=fluctuations,
        )

    @signal(tags=["enm", "reduction"])
    @arg_digest()
    def reduce(
        self,
        nodes,
        *,
        masses=None,
        retain_environment=False,
        environment_motion="relaxed",
    ):
        """Reduce the network to selected nodes, preserving their source atom IDs.

        The default relaxes the environment by Schur complement. With
        ``environment_motion="fixed"``, use the retained principal block of
        the full operator, including the stiffness of contacts to fixed nodes.
        With masses, include inertia from any environmental displacement.
        Pass one positive mass per source node, in
        relative mass units or as a mass quantity converted to dalton.
        Set ``retain_environment=True`` to include the environment when
        reconstructing displacements on the source node axis.
        """
        from .. import _rust

        if environment_motion not in ("relaxed", "fixed"):
            invalid("environment_motion", "relaxed or fixed environment nodes")
        axis = self._axis(nodes)
        operator = self.get_force_constant_matrix()
        kept = coordinates_axis(axis, self._components)
        if environment_motion == "fixed":
            reduced = operator[np.ix_(kept, kept)]
            transform = (
                np.zeros((len(operator) - len(kept), len(kept)))
                if retain_environment
                else None
            )
        else:
            try:
                reduced, transform = _rust.relax(
                    operator, kept, masses is not None or retain_environment
                )
            except ValueError as error:
                raise InvalidSpectrumError(
                    extra={"model": "ENM reduction", "reason": str(error)}
                ) from error
        if self._components == 1 and environment_motion == "relaxed":
            # A reduced Kirchhoff matrix retains the exact constant null mode.
            np.fill_diagonal(reduced, 0.0)
            np.fill_diagonal(reduced, -reduced.sum(axis=1))
        effective_mass = None
        mass_record = None
        if masses is not None:
            relative = isinstance(masses, (tuple, list, np.ndarray))
            if relative:
                mass = np.asarray(masses, dtype=float)
            else:
                mass = np.asarray(puw.get_value(masses, to_unit="dalton"), dtype=float)
            if (
                mass.shape != (self.n_nodes,)
                or np.any(~np.isfinite(mass))
                or np.any(mass <= 0)
            ):
                invalid("masses", "one finite positive mass per source node")
            mass_record = {
                "value": mass.tolist(),
                "unit": "dimensionless" if relative else "dalton",
            }
            mass = np.repeat(mass, self._components)
            effective_mass = np.diag(mass[kept])
            if environment_motion == "relaxed":
                others = np.flatnonzero(~np.isin(np.arange(len(mass)), kept))
                factors = transform.T * np.sqrt(mass[others])
                effective_mass += _rust.covariance(factors, factors)
        return ReducedNetwork(
            self,
            axis,
            reduced,
            mass_matrix=effective_mass,
            source_masses=mass_record,
            environment_transform=transform if retain_environment else None,
            environment_motion=environment_motion,
        )


class ReducedNetwork(NetworkAnalysis):
    """A relaxed network on selected nodes with an independently solved spectrum."""

    def __init__(
        self,
        source,
        positions,
        operator,
        *,
        mass_matrix=None,
        source_masses=None,
        environment_transform=None,
        environment_motion="relaxed",
        method="VSA",
    ):
        self.molecular_system = source.molecular_system
        self._input_syntax = source._input_syntax
        self._input_structure_index = source._input_structure_index
        self._components = source._components
        self._network = source._network
        self._source_model_type = type(source)
        self._source_positions = np.asarray(positions).copy()
        if self._components == 3:
            from ..variants import _anm_reassembly_options

            self._source_options = _anm_reassembly_options(source)
        self._coordinate_snapshot = source._coordinates()[positions].copy()
        self.spring = source._network.spring
        self._internal_scale_mixed = source._method_has_normalized_internal_terms()
        self.n_nodes = len(positions)
        self.atom_indices = source.atom_indices[positions].copy()
        self.atom_indices.flags.writeable = False
        environment_axis = np.flatnonzero(
            ~np.isin(np.arange(source.n_nodes), positions)
        )
        self._source_atom_indices = source.atom_indices.copy()
        self._environment_atom_indices = source.atom_indices[environment_axis].copy()
        self._environment_transform = environment_transform
        self._environment_motion = environment_motion
        self._environment_coordinates = None
        if environment_transform is not None:
            self._environment_transform.flags.writeable = False
            self._environment_coordinates = source._coordinates()[
                environment_axis
            ].copy()
            self._environment_coordinates.flags.writeable = False
        self._source_masses = source_masses
        self.operator = operator
        self._method = method
        self._source_methods = tuple(source._citations())
        self.mass_matrix = mass_matrix
        self._minimum_effective_mass = 1.0
        self.operator.flags.writeable = False
        self._eigenvalues = None
        self._eigenvectors = None
        self._credit("reduce")

    def _citations(self):
        if self._environment_motion == "fixed":
            return list(self._source_methods)
        return [*self._source_methods, self._method]

    def _coordinates(self):
        return self._coordinate_snapshot

    @property
    def environment_atom_indices(self):
        """Original atom indices excluded from the reduced model's node axis."""
        return self._environment_atom_indices.copy()

    def _lift_environment(self, displacements):
        """Map a batch of retained Cartesian fields to the ordered environment."""
        lifted = (
            displacements.reshape(len(displacements), -1)
            @ self._environment_transform.T
        )
        return lifted.reshape(
            len(displacements), len(self._environment_atom_indices), self._components
        )

    def _model_metadata(self):
        metadata = super()._model_metadata()
        if self._method == "VSA":
            metadata["relaxation"] = {
                "source_node_atom_indices": self._source_atom_indices.tolist(),
                "environment_atom_indices": self._environment_atom_indices.tolist(),
                "environment_map_retained": self._environment_transform is not None,
                "source_masses": deepcopy(self._source_masses),
                "environment_motion": self._environment_motion,
            }
        if hasattr(self, "membrane"):
            metadata["membrane"] = deepcopy(self.membrane.parameters)
        if hasattr(self, "crystal"):
            metadata["crystal"] = deepcopy(self.crystal)
        return metadata

    def get_force_constant_matrix(self):
        """Return the dimensionless reduced force-constant matrix."""
        self._credit("get_force_constant_matrix")
        return self.operator.copy()

    def _solve(self):
        if self._eigenvalues is not None:
            return
        from .. import _rust

        matrix = self.operator
        if self.mass_matrix is not None:
            mass_values, mass_vectors = diagonalize_rust(self.mass_matrix)
            if np.any(mass_values <= 0):
                raise InvalidSpectrumError(
                    extra={
                        "model": "VSA",
                        "reason": "mass metric is not positive definite",
                    }
                )
            self._minimum_effective_mass = float(mass_values.min())
            factors = mass_vectors / np.sqrt(np.sqrt(mass_values))
            whitening = _rust.covariance(factors, factors)
            matrix = _rust.project(matrix, whitening)
        values, vectors = diagonalize_rust(matrix)
        values, vectors = validate_spectrum(
            values,
            vectors,
            expected_zero_modes=0,
            model="reduced ENM",
            allow_extra_zero_modes=True,
            allow_empty=True,
        )
        if self.mass_matrix is not None:
            vectors = whitening @ vectors
        self._eigenvalues, self._eigenvectors = values, vectors

    def get_eigenvalues(self, include_null_modes=False):
        """Return ascending positive eigenvalues, optionally including null modes."""
        self._solve()
        return (
            self._eigenvalues.copy()
            if include_null_modes
            else self._eigenvalues[self._eigenvalues > 0]
        )

    def get_modes(self):
        """Return positive modes in node order with ANM Cartesian components."""
        self._solve()
        modes = self._eigenvectors[:, self._eigenvalues > 0].T
        return modes.reshape(-1, self.n_nodes, 3) if self._components == 3 else modes
