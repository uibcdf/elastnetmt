import time

import molsysmt as msm
import numpy as np
import numpy.linalg as la
import smonitor
from argdigest import arg_digest

from elastnetmt import pyunitwizard as puw
from elastnetmt._private.arguments import invalid
from elastnetmt._private.engines import (
    build_edge_operator,
    build_hessian_parallel,
    build_hessian_rust,
    diagonalize_gpu,
    diagonalize_rust,
    select_engine,
)
from elastnetmt._private.interpolation import (
    interpolation_references,
    prepare_projection,
)
from elastnetmt._private.matrix_kernels import build_hessian
from elastnetmt._private.network_analysis import NetworkAnalysis
from elastnetmt._private.spectral import validate_spectrum
from elastnetmt.model.elastic_network_model import ElasticNetworkModel


class AnisotropicNetworkModel(NetworkAnalysis, ElasticNetworkModel):
    """Calculate directional modes of a fully constrained unit-spring network.

    The Hessian uses coordinates converted explicitly to nanometers. With
    normalized springs, eigenvalues and mode vectors are dimensionless;
    derived spectral frequencies are not physical frequencies.

    Attributes
    ----------
    hessian_matrix : numpy.ndarray or None
        Matrix of shape (3 * n_nodes, 3 * n_nodes) after a successful solve.
    engine : str
        Requested construction/decomposition engine.
    engine_used : str or None
        Resolved engine after a successful solve.
    stiffness : None
        Physical stiffness calibration is currently unimplemented.

    Examples
    --------
    >>> from importlib.resources import as_file, files
    >>> from elastnetmt import AnisotropicNetworkModel
    >>> resource = files('molsysmt').joinpath('data/pdb/1tcd.pdb')
    >>> with as_file(resource) as path:
    ...     anm = AnisotropicNetworkModel(str(path), engine='vectorized', pbc=False)
    >>> assert anm.get_modes().shape == (3 * anm.n_nodes - 6, anm.n_nodes, 3)
    >>> assert anm.get_eigenvalues().shape == (3 * anm.n_nodes - 6,)
    """

    _minimum_nodes = 3
    _components = 3
    _fixed_orientation = False

    @arg_digest()
    def __init__(
        self,
        molecular_system,
        selection='atom_name=="CA"',
        structure_index=0,
        cutoff="12 angstroms",
        stiffness=None,
        engine="auto",
        syntax="MolSysMT",
        *,
        pbc=True,
        spring=1.0,
        skip_digestion=False,
    ):
        """Initialize an ANM model with lazy spectral evaluation.

        Parameters
        ----------
        molecular_system : object
            Molecular system in a form supported by MolSysMT.
        selection : str, default='atom_name=="CA"'
            Node expression; at least three finite, distinct nodes are required.
        structure_index : int, default=0
            Zero-based input structure index.
        cutoff : str or quantity, default='12 angstroms'
            Positive distance defining contacts, or "all" for every pair.
        stiffness : None, default=None
            Reserved for physical spring calibration. Other values are rejected.
        engine : {'auto', 'rust', 'vectorized', 'parallel', 'gpu'}, default='auto'
            Auto uses the Rust constructor and NumPy LAPACK for dense spectra.
            Explicit rust uses the bundled serial Faer eigensolver.
            Vectorized uses NumPy; parallel requires Numba; GPU requires CuPy.
            Missing or broken requested engines fail without substitution.
        syntax : str, default='MolSysMT'
            Node-selection language.
        pbc : bool, default=True
            Use minimum-image geometry when a box is present.
        spring
            Constant, spring law, or callable for dimensionless weights.
            The default is 1.0. See ElasticNetworkModel.

        Raises
        ------
        elastnetmt.ArgumentError
            If arguments or selected coordinates are invalid.

        Notes
        -----
        Isolated ANM requires six numerical zero modes. Periodic ANM removes
        the actual numerical kernel, including translations and any other
        unconstrained directions, since fixed cells can break rotation symmetry.
        """
        super().__init__(
            molecular_system,
            selection=selection,
            structure_index=structure_index,
            cutoff=cutoff,
            syntax=syntax,
            pbc=pbc,
            spring=spring,
            skip_digestion=skip_digestion,
        )
        self.hessian_matrix = None
        self.n_zero_modes = None
        self.stiffness = stiffness
        self.engine = engine
        self.engine_used = None

    def _assemble_operator(self, engine_to_use):
        coords = self._network.coordinates
        if self._network.periodic or not np.all(self._weights == 1.0):
            edges = self._network.edges
            i, j = edges.T
            vectors = self._network.edge_vectors
            if vectors is None:
                vectors = coords[j] - coords[i]
            matrix = build_edge_operator(
                self.n_nodes, edges, vectors, self._weights, 3, engine=engine_to_use
            )
        elif engine_to_use == "rust":
            matrix = build_hessian_rust(coords, self.contacts)
        elif engine_to_use == "parallel":
            matrix = build_hessian_parallel(coords, self.contacts, self.n_nodes)
        else:
            matrix = self._build_hessian_vectorized(coords)
        matrix = self._augment_operator(matrix)
        return matrix

    def _solve(self):
        if self._eigenvalues is not None:
            return
        t_start = time.time()
        engine_to_use = select_engine(self.engine)
        matrix = self._assemble_operator(engine_to_use)
        if engine_to_use == "gpu":
            values, vectors = diagonalize_gpu(matrix)
            solver = "CuPy"
        elif self.engine == "rust":
            values, vectors = diagonalize_rust(matrix)
            solver = "Faer"
        else:
            values, vectors = la.eigh(matrix)
            solver = "NumPy LAPACK"

        raw_values = values
        fixed_frame = self._network.periodic or self._fixed_orientation
        values, vectors = validate_spectrum(
            values,
            vectors,
            expected_zero_modes=3 if fixed_frame else 6,
            model="ANM",
            allow_extra_zero_modes=fixed_frame,
        )
        nullity = int(np.count_nonzero(values == 0))
        raw_max_rigid_ev = float(np.max(np.abs(raw_values[:nullity])))

        smonitor.emit(
            "DEBUG",
            "elastnetmt.model.spectral_stats",
            source="elastnetmt.model.AnisotropicNetworkModel",
            extra={
                "max_rigid_ev": raw_max_rigid_ev,
                "first_vibrational_ev": float(values[nullity]),
                "spectral_gap": float(values[nullity] - values[nullity - 1]),
            },
        )

        n_modes = 3 * self.n_nodes
        modes = vectors.T.reshape(n_modes, self.n_nodes, 3)[nullity:]
        t_end = time.time()
        smonitor.emit(
            "INFO",
            "elastnetmt.model.make_model",
            source="elastnetmt.model.AnisotropicNetworkModel",
            extra={
                "engine": engine_to_use,
                "nodes": self.n_nodes,
                "time": t_end - t_start,
            },
        )
        self.n_zero_modes = nullity
        self.hessian_matrix = matrix
        self._eigenvalues, self._eigenvectors = values, vectors
        self._frequencies = np.sqrt(values[nullity:])
        self._modes = modes
        for cached in (matrix, values, vectors, self._frequencies, self._modes):
            cached.flags.writeable = False
        self._solved_engine = self.engine
        self.engine_used = engine_to_use
        self.solver_used = solver
        self._credit("solve")

    def _augment_operator(self, matrix):
        return matrix

    def _reset_spectral_results(self):
        super()._reset_spectral_results()
        self.hessian_matrix = None
        self.n_zero_modes = None

    def _build_hessian_vectorized(self, coords):
        return build_hessian(coords, self.contacts)

    def get_eigenvalues(self, include_rigid_modes=False):
        """Return ascending dimensionless Hessian eigenvalues.

        Parameters
        ----------
        include_rigid_modes : bool, default=False
            Include the numerical null modes when true.

        Returns
        -------
        numpy.ndarray
            Length 3 * n_nodes minus the nullity, or 3 * n_nodes including
            rigid modes. Treat this cached array/view as read-only.

        Raises
        ------
        elastnetmt.DegenerateNetworkError
            If the network has additional unconstrained motions.
        elastnetmt.InvalidSpectrumError
            If the numerical decomposition violates the spectrum contract.
        ImportError
            If the requested optional engine cannot be loaded.
        """
        self._solve()
        if include_rigid_modes:
            return self._eigenvalues
        return self._eigenvalues[self.n_zero_modes :]

    def get_modes(self):
        """Return dimensionless directional modes without rigid motions.

        Returns
        -------
        numpy.ndarray
            Shape ``(n_positive_modes, n_nodes, 3)``. Mode k corresponds to get_eigenvalues()[k]. Node order follows
            atom_indices. Treat the cached array as read-only.

        Raises
        ------
        elastnetmt.DegenerateNetworkError
            If the network is disconnected or geometrically underconstrained.
        elastnetmt.InvalidSpectrumError
            If eigenpairs are invalid.

        Notes
        -----
        Mode indexing is zero-based over the positive spectrum. Eigenvector
        signs and bases within degenerate subspaces may vary between backends.
        """
        self._solve()
        return self._modes

    @arg_digest()
    def trajectory_along_mode(
        self,
        mode=0,
        selection="all",
        amplitude="6.0 angstroms",
        oscillation_steps=60,
        syntax="MolSysMT",
        interpolation_engine="vectorized",
        *,
        interpolation_scope="global",
    ):
        """Generate sinusoidal target-atom displacements along one ANM mode.

        Parameters
        ----------
        mode : int, default=0
            Zero-based non-rigid mode index, as returned by get_modes().
        selection : str, default='all'
            Target atoms for interpolation, independent of the node selection.
        amplitude : str or quantity, default='6.0 angstroms'
            Finite nonnegative maximum target-atom displacement with length units.
        oscillation_steps : int, default=60
            Positive number of structures in one cycle, with the endpoint excluded.
        syntax : str, default='MolSysMT'
            Target-selection language.
        interpolation_engine : {'auto', 'vectorized', 'parallel', 'gpu'}, default='vectorized'
            LinDelInt engine, independent of the model engine. Explicit choices
            apply when interpolating onto unmodeled atoms.
        interpolation_scope : {'global', 'chain', 'component'}, default='global'
            Anchor neighborhood for interpolation. Chain and component
            scopes leave destination groups with no anchors fixed.

        Returns
        -------
        molsysmt.MolSys
            Selected target atoms with oscillation_steps structures. Coordinates
            are generated in nanometers; the initial model is unchanged.

        Raises
        ------
        elastnetmt.ArgumentError
            If mode, target selection, amplitude or structure count is invalid.
        elastnetmt.DegenerateNetworkError
            If the node network is underconstrained.
        elastnetmt.InvalidSpectrumError
            If the model decomposition is invalid.
        ImportError
            If LinDelInt or a requested optional backend cannot be loaded.

        Notes
        -----
        Modeled atoms retain their exact mode direction. Normalize the
        projected direction by its maximum target-atom norm,
        then apply amplitude once. The sampled maximum equals amplitude when
        the sample includes a sine extremum, for example with eight structures.
        The vectorized default is the tracked workaround for lindelint#8.
        """
        self._solve()
        if mode >= len(self._modes):
            invalid("mode", f"an index smaller than {len(self._modes)}")
        coords_nodes = msm.get(
            self.molecular_system,
            element="atom",
            selection=self.atom_indices,
            coordinates=True,
        )
        coords_nodes = puw.get_value(coords_nodes[0], to_unit="nanometers")
        mode_vec = self._modes[mode]
        target_indices = msm.select(
            self.molecular_system, selection=selection, syntax=syntax
        )
        if len(target_indices) == 0:
            invalid("selection", "at least one target atom")
        target_system = msm.extract(self.molecular_system, selection=target_indices)
        coords_target = msm.get(
            target_system, element="atom", selection="all", coordinates=True
        )
        coords_target_nm = puw.get_value(coords_target[0], to_unit="nanometers")
        projection = prepare_projection(
            self.molecular_system,
            self.atom_indices,
            target_indices,
            interpolation_scope,
        )
        direction, resolved_engine = projection.apply(
            coords_nodes, mode_vec, coords_target_nm, interpolation_engine
        )
        # Eigenvectors are dimensionless: normalize their interpolated direction
        # and apply the explicit physical amplitude once.
        amplitude_val = puw.get_value(amplitude, to_unit="nanometers")
        max_mode_norm = np.max(np.linalg.norm(direction, axis=1))
        factor = amplitude_val / max_mode_norm if max_mode_norm > 0 else 0.0
        frames = []
        for step in range(oscillation_steps):
            phase = 2.0 * np.pi * step / oscillation_steps
            displacement = factor * np.sin(phase) * direction
            frames.append(coords_target_nm + displacement)
        new_coords = puw.quantity(np.array(frames), "nanometers")
        target_system = msm.remove(target_system, structure_indices=0)
        msm.append_structures(target_system, new_coords, in_place=True)
        smonitor.emit(
            "INFO",
            "elastnetmt.model.trajectory",
            source="elastnetmt.model.AnisotropicNetworkModel",
            extra={
                "interpolation_engine": resolved_engine,
                "interpolation_scope": interpolation_scope,
                "mode": mode,
                "amplitude_nm": float(amplitude_val),
                "n_frames": oscillation_steps,
            },
        )
        self._credit(
            "trajectory_along_mode", *interpolation_references(resolved_engine)
        )
        return target_system
