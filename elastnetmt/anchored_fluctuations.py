"""Third- and fourth-order geometry of a connected scalar elastic network."""

from dataclasses import dataclass

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import NumericResultArchive, atom_axis, numeric_digest
from ._private.arguments import invalid
from ._private.network_analysis import ReducedNetwork
from ._private.smonitor import InvalidSpectrumError
from .model import GaussianNetworkModel


def _log_volume(gram):
    """Log determinant after scaling each anchored direction to unit length."""
    diagonal = np.diag(gram)
    if not np.isfinite(gram).all() or np.any(diagonal <= 0):
        return np.nan
    scale = np.sqrt(diagonal)
    normalized = (gram / scale[:, None]) / scale[None, :]
    sign, value = np.linalg.slogdet(normalized)
    if sign <= 0 or value > 1e-12 or np.linalg.eigvalsh(normalized)[0] <= 0:
        return np.nan
    return min(float(value), 0.0)


@dataclass(frozen=True)
class AnchoredFluctuations(NumericResultArchive):
    """Relative GNM fluctuations with the first selected node as anchor.

    The Gram matrix indexes the remaining two or three nodes. A diagonal
    entry is the relative fluctuation of that node against the anchor.
    The normalized determinant and its complement use the same ordered
    atoms and differ in the interpretation of the endpoints.
    """

    node_atoms: np.ndarray
    gram: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.anchored_fluctuations@1"
    _units = {"gram": "dimensionless"}

    @property
    def structure_index(self):
        """Original source structure index."""
        return self.parameters["model"]["source_frame"]

    @property
    def normalized_determinant(self):
        """Gram determinant divided by the product of its diagonal entries."""
        return float(np.exp(_log_volume(self.gram)))

    @property
    def complement(self):
        """One minus the normalized determinant, stable near orthogonality."""
        return float(-np.expm1(_log_volume(self.gram)))

    def _digest(self):
        settings = {k: v for k, v in self.parameters.items() if k != "digest"}
        return numeric_digest(
            [settings, self.attribution],
            dict(node_atoms=self.node_atoms, gram=self.gram),
        )

    def _check_archive(self):
        atoms = atom_axis(self.node_atoms)
        model = self.parameters.get("model")
        size = len(atoms) - 1
        if (
            size not in (2, 3)
            or self.gram.shape != (size, size)
            or self.gram.dtype.kind != "f"
            or not np.array_equal(self.gram, self.gram.T)
            or not np.isfinite(_log_volume(self.gram))
            or self.parameters.get("anchor_atom") != atoms[0]
            or self.parameters.get("n_modes") != "all"
            or not isinstance(model, dict)
            or not isinstance(model.get("node_map"), dict)
            or not np.isin(atoms, atom_axis(model["node_map"].get("atom_index"))).all()
            or self.attribution.get("operation") != "anchored_fluctuations"
            or self.parameters.get("digest") != self._digest()
        ):
            invalid(
                "path", "a positive anchored Gram matrix on the recorded ordered nodes"
            )

    def save(self, path):
        """Save the ordered atom identities, Gram matrix and original attribution."""
        self._check_archive()
        super().save(path)


@signal(tags=["enm", "fluctuations"])
@arg_digest()
def anchored_fluctuations(model, nodes, *, dense_memory_mib=256):
    """Evaluate the normalized Laplacian minor for three or four ordered nodes.

    Parameters
    ----------
    model : GaussianNetworkModel or ``ReducedNetwork``
        Connected, isolated GNM or its statically relaxed scalar reduction.
        All positive modes are used.
    nodes : list of int or numpy.ndarray
        Three or four distinct zero-based model positions, anchor first.
        Permuting the other nodes preserves the normalized determinant.
    dense_memory_mib : float, default=256
        Dense spectrum workspace budget.

    Returns
    -------
    AnchoredFluctuations
        Gram matrix of displacements relative to the anchor, its normalized
        determinant and the complementary convention.

    Notes
    -----
    Following Senguler Ciftci and Erman (doi:10.1002/prot.70188), compare
    relative fluctuations sharing one anchor. For anchor i and nodes a, b,
    the matrix entry is (R(i,a) + R(i,b) - R(a,b)) / 2. A normalized
    determinant near one means orthogonal displacement differences in
    the GNM covariance metric. Keep the anchor and convention fixed when
    comparing variants. The statistic does not measure a transition rate.

    Examples
    --------
    Compute a quartet with model position 3 as the anchor.

    .. code-block:: python

        quartet = enm.anchored_fluctuations(model, [3, 5, 6, 7])
        print(quartet.node_atoms, quartet.normalized_determinant)
    """
    relaxed = (
        isinstance(model, ReducedNetwork)
        and model._components == 1
        and model._environment_motion == "relaxed"
        and model.mass_matrix is None
    )
    if (
        type(model) is not GaussianNetworkModel and not relaxed
    ) or model._network.periodic:
        invalid("model", "a nonperiodic GNM or its statically relaxed scalar reduction")
    axis = model._axis(nodes)
    if len(axis) not in (3, 4):
        invalid("nodes", "three or four distinct node positions with the anchor first")
    with _without_tracking():
        model.solve_modes("all", dense_memory_mib=dense_memory_mib)
        factors, _ = model._spectral_factors()
        relative = factors[axis[1:]] - factors[axis[0]]
        gram = relative @ relative.T
        gram = (gram + gram.T) * 0.5
        if not np.isfinite(_log_volume(gram)):
            raise InvalidSpectrumError(
                extra={"model": "GNM", "reason": "unresolved anchored Gram determinant"}
            )
        atoms = model.atom_indices[axis]
        params = dict(
            model=model._model_metadata(), anchor_atom=int(atoms[0]), n_modes="all"
        )
    result = AnchoredFluctuations(
        atoms,
        gram,
        params,
        record("anchored_fluctuations", [*model._citations(), "laplacian_minors"]),
    )
    params["digest"] = result._digest()
    return result
