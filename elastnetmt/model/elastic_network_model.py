from contextlib import contextmanager
from copy import deepcopy

import molsysmt as msm
import numpy as np
import smonitor
from argdigest import arg_digest
from depdigest import dep_digest

from elastnetmt._private.arguments import invalid
from elastnetmt._private.contacts import get_contacts
from elastnetmt._private.smonitor import emit_catalog
from elastnetmt.springs import (
    AtomicContactSpring,
    AtomicDistanceSpring,
    EDENMSpring,
    FootprintSpring,
    HinsenSpring,
    InversePowerSpring,
    MultiscaleSpring,
    SecondaryStructureSpring,
    SequenceSpring,
    TypedRadiusSpring,
    _PreparedSpringWeights,
    _RadiusWeights,
    edge_weights,
)


class ElasticNetworkModel:
    """Represent selected molecular nodes and their cutoff contact map.

    The base class builds contacts; use GaussianNetworkModel or
    AnisotropicNetworkModel for spectral calculations.

    Attributes
    ----------
    molecular_system : molsysmt.MolSys
        Converted molecular system containing the chosen input structure.
    atom_indices : numpy.ndarray
        Node indices in the converted system, in contact-matrix order.
    n_nodes : int
        Number of selected nodes.
    cutoff : quantity
        Contact threshold standardized with PyUnitWizard.

    Examples
    --------
    Use the PDB bundled with MolSysMT without downloading a structure.

    >>> from importlib.resources import as_file, files
    >>> from elastnetmt import ElasticNetworkModel
    >>> resource = files('molsysmt').joinpath('data/pdb/1tcd.pdb')
    >>> with as_file(resource) as path:
    ...     network = ElasticNetworkModel(str(path))
    >>> assert network.contacts.shape == (network.n_nodes, network.n_nodes)
    >>> assert not network.contacts.diagonal().any()
    """

    _minimum_nodes = 1

    @contextmanager
    def _restore_state_on_failure(self):
        """Restore attribute references if an assignment-only calculation fails.

        Consumers must allocate new arrays rather than mutate borrowed cached
        arrays in place. This preserves existing caches without copying dense
        matrices for each candidate cutoff, including on interruption.
        """
        previous = self.__dict__.copy()
        try:
            yield
        except BaseException:
            self.__dict__.clear()
            self.__dict__.update(previous)
            raise

    @arg_digest()
    def __init__(
        self,
        molecular_system,
        selection='atom_name=="CA"',
        structure_index=0,
        cutoff="12 angstroms",
        syntax="MolSysMT",
        *,
        pbc=True,
        spring=1.0,
        skip_digestion=False,
    ):
        """Initialize a contact network from one molecular structure.

        Parameters
        ----------
        molecular_system : object
            Molecular system in a form accepted by MolSysMT, such as a PDB path.
        selection : str, default='atom_name=="CA"'
            MolSysMT selection expression defining the network nodes.
        structure_index : int, default=0
            Zero-based input structure index; must be nonnegative.
        cutoff : str or quantity, default='12 angstroms'
            Positive distance with units, or "all" for all distinct pairs.
        syntax : str, default='MolSysMT'
            Selection language interpreted by MolSysMT.
        pbc : bool, default=True
            Use minimum-image geometry when the selected structure has a box.
        spring
            Constant, spring law, or callable for dimensionless weights.
            The default is 1.0. Built-in laws include HinsenSpring, InversePowerSpring,
            SequenceSpring, SecondaryStructureSpring, EDENMSpring,
            TypedRadiusSpring, AtomicContactSpring, AtomicDistanceSpring, FootprintSpring and
            MultiscaleSpring. A callable receives
            lengths and source atom pairs and returns one weight per edge.

        Raises
        ------
        elastnetmt.ArgumentError
            If the cutoff or node coordinates are invalid, nodes coincide,
            or the selection has fewer nodes than the model requires.

        Notes
        -----
        The base class permits one node; GNM requires two and ANM three.
        Construction validates coordinates and builds contacts. Subclasses
        validate connectivity and geometric constraints when solving.
        """

        self._input_molecular_system = molecular_system
        self._input_selection = selection
        self._input_structure_index = structure_index
        self._input_syntax = syntax
        self.pbc = pbc
        self.spring = spring
        if cutoff is None:
            invalid("cutoff", "a positive scalar length for a new network")

        self.molecular_system = msm.convert(
            molecular_system,
            to_form="molsysmt.MolSys",
            structure_indices=structure_index,
        )

        self.atom_indices = None
        self.n_nodes = 0
        self.cutoff = None
        self._contact_matrix = None

        self._eigenvalues = None
        self._eigenvectors = None
        self._frequencies = None
        self._modes = None

        self.calculate_contacts(selection=selection, cutoff=cutoff, syntax=syntax)

    @arg_digest()
    def calculate_contacts(self, selection=None, cutoff=None, syntax=None):
        """Rebuild contacts and invalidate dependent spectra and calibration.

        Parameters
        ----------
        selection : str or None, default=None
            Node expression. None reuses the original constructor selection.
        cutoff : str, quantity or None, default=None
            Positive scalar length. None retains the current cutoff.
        syntax : str or None, default=None
            Selection language. None reuses the constructor syntax.

        Returns
        -------
        None
            Update contacts, node indices and cutoff in place.

        Raises
        ------
        elastnetmt.ArgumentError
            If the selection, coordinates or cutoff violate the input contract.

        Notes
        -----
        Assigning a new ``spring`` stages the law for the next contact build.
        Results retain the last successfully prepared law until then.
        A failed update preserves the previous state. Diagnostics for isolated
        or low-degree nodes do not establish connectedness; spectral queries
        enforce the subclass's null-mode contract.
        """
        if selection is None:
            selection = self._input_selection
        if cutoff is None:
            cutoff = self.cutoff
        if syntax is None:
            syntax = self._input_syntax

        prepared = get_contacts(
            self.molecular_system,
            selection=selection,
            structure_index=0,
            cutoff=cutoff,
            syntax=syntax,
            minimum_nodes=self._minimum_nodes,
            pbc=self.pbc,
            directional=getattr(self, "_components", 1) == 3,
        )

        with self._restore_state_on_failure():
            self._set_contacts(prepared)

    def _set_contacts(self, prepared):
        """Adopt validated contacts and invalidate every dependent calculation."""

        # A pending change must never relabel an already solved network.
        spring = self.spring
        if isinstance(spring, (HinsenSpring, InversePowerSpring, MultiscaleSpring)):
            spring = deepcopy(spring)
        prepared.spring = spring
        if (
            isinstance(spring, SequenceSpring)
            and type(spring).weights is SequenceSpring.weights
        ):
            spring = spring._prepare(self.molecular_system)
        elif isinstance(spring, (AtomicContactSpring, AtomicDistanceSpring)):
            spring = spring._prepare(self.molecular_system, prepared)
        elif isinstance(spring, FootprintSpring):
            spring = spring._prepare(prepared.atom_indices)
        elif isinstance(spring, SecondaryStructureSpring):
            spring = spring._prepare(self.molecular_system, prepared.atom_indices)
        elif isinstance(spring, (EDENMSpring, TypedRadiusSpring)):
            spring = spring._prepare(self.molecular_system)
        if isinstance(spring, _RadiusWeights):
            spring.validate_cutoff(prepared.cutoff, prepared.atom_indices)
        if isinstance(spring, _PreparedSpringWeights):
            prepared.spring_context = spring
        weights = edge_weights(
            spring,
            prepared.distances,
            prepared.atom_indices[prepared.edges],
            self.molecular_system,
        )
        if np.any(weights == 0):
            inactive = weights == 0
            prepared.edges = prepared.edges[~inactive]
            if prepared.edge_vectors is not None:
                prepared.edge_vectors = prepared.edge_vectors[~inactive]
            prepared.distances = prepared.distances[~inactive]
            weights = weights[~inactive]

        prepared.atom_indices.flags.writeable = False
        self._network = prepared
        self._weights = weights
        self._contact_matrix = None
        self.atom_indices = prepared.atom_indices
        self.cutoff = prepared.cutoff
        self.n_nodes = len(prepared.atom_indices)

        # --- SMonitor Instrumentation: Network Metrics ---
        node_degrees = np.bincount(prepared.edges.ravel(), minlength=self.n_nodes)
        avg_degree = np.mean(node_degrees)
        std_degree = np.std(node_degrees)
        isolated_nodes = np.where(node_degrees == 0)[0]

        smonitor.emit(
            "DEBUG",
            "elastnetmt.model.selection",
            source="elastnetmt.model.ElasticNetworkModel",
            extra={
                "n_nodes": self.n_nodes,
                "avg_degree": float(avg_degree),
                "std_degree": float(std_degree),
            },
        )

        if len(isolated_nodes) > 0:
            emit_catalog(
                "ENM-W001",
                cutoff=self.cutoff,
                n_isolated=len(isolated_nodes),
                source="elastnetmt.model.ElasticNetworkModel",
            )

        if avg_degree < 4.0:
            emit_catalog(
                "ENM-W005",
                avg_degree=float(avg_degree),
                source="elastnetmt.model.ElasticNetworkModel",
            )

        self._reset_spectral_results()

    @property
    def contacts(self):
        """Symmetric Boolean adjacency of shape ``(n_nodes, n_nodes)``.

        The diagonal is false. The read-only matrix is materialized and cached on first
        access.
        """
        if self._contact_matrix is None:
            contact_matrix = np.zeros((self.n_nodes, self.n_nodes), dtype=bool)
            i, j = self._network.edges.T
            contact_matrix[i, j] = contact_matrix[j, i] = True
            contact_matrix.flags.writeable = False
            self._contact_matrix = contact_matrix
        return self._contact_matrix

    @property
    def contact_weights(self):
        """Return the dimensionless spring weight on every active node pair.

        This read-only snapshot has shape ``(n_nodes, n_nodes)`` in
        ``atom_indices`` order. It is symmetric with zeros on the diagonal
        and for absent contacts. Sum the strict upper triangle to count
        each spring once. Values reflect the last successful contact build
        on the selected structure. Changing ``spring`` takes effect on the
        next build.

        Only scalar edge weights are included. Additional bending, torsion
        and environmental terms belong to the force constant matrix.
        Each access allocates a new dense array.
        """
        matrix = np.zeros((self.n_nodes, self.n_nodes), dtype=float)
        i, j = self._network.edges.T
        matrix[i, j] = matrix[j, i] = self._weights
        matrix.flags.writeable = False
        return matrix

    @classmethod
    def parameter_free(cls, molecular_system, **kwargs):
        """Build an all-pair GNM or ANM with inverse-square springs."""
        return cls(
            molecular_system, cutoff="all", spring=InversePowerSpring(), **kwargs
        )

    def _reset_spectral_results(self):
        self._eigenvalues = None
        self._eigenvectors = None
        self._frequencies = None
        self._modes = None
        self._solved_engine = None
        self.engine_used = None
        self.solver_used = None
        self.last_attribution = None

    @dep_digest("matplotlib")
    def show_contact_map(self, cmap="binary"):
        """Display the current adjacency matrix with Matplotlib.

        Parameters
        ----------
        cmap : str or matplotlib.colors.Colormap, default='binary'
            Colormap passed to Matplotlib.

        Returns
        -------
        None
            Display the figure using the active Matplotlib backend.

        Raises
        ------
        ImportError
            If the plotting dependency is unavailable or cannot initialize.
        """
        from matplotlib import pyplot as plt

        plt.matshow(self.contacts, cmap=cmap)
        plt.title(f"Contact Map (Cutoff: {self.cutoff})")
        return plt.show()

    @dep_digest("nglview")
    def view(self, protein=True, network=False, representation="cartoon"):
        """Create a molecular viewer through MolSysMT.

        Parameters
        ----------
        protein : bool, default=True
            Retain the initial representation. False calls the viewer's clear
            operation and requires that the returned viewer support it.
        network : bool, default=False
            Reserved flag; contact-network rendering is currently unimplemented.
        representation : str, default='cartoon'
            Reserved argument; the delegated viewer's default is currently used.

        Returns
        -------
        object
            Viewer returned by MolSysMT; its type depends on the provider.

        Raises
        ------
        ImportError
            If NGLView or the provider's selected viewer is unavailable.

        Notes
        -----
        Interactive display requires a compatible notebook frontend. For
        ENM overlays, see the separate MolSysViewer add-on.
        """
        view = msm.view(self.molecular_system)
        if not protein:
            view.clear()
        if network:
            pass
        return view
