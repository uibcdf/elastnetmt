"""Third- and fourth-order geometry of a connected scalar elastic network."""

from copy import copy
from dataclasses import dataclass
from os import PathLike

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import NumericResultArchive, atom_axis, numeric_digest
from ._private.arguments import invalid
from ._private.contact_graph import atom_correspondence
from ._private.network_analysis import ReducedNetwork
from ._private.smonitor import InvalidSpectrumError
from .model import GaussianNetworkModel


def _check_scalar(model):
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
    _check_scalar(model)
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


@dataclass(frozen=True)
class AnchoredFluctuationScan(NumericResultArchive):
    """One ordered anchor group and a sequence of possible final nodes.

    The first fixed atom defines the anchor. Both axes contain original
    atom indices. Log determinants keep the complement stable close to one.
    """

    fixed_atoms: np.ndarray
    mediator_atoms: np.ndarray
    log_determinants: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.anchored_fluctuation_scan@1"
    _units = {"log_determinants": "dimensionless"}

    @property
    def structure_index(self):
        """Original source structure index."""
        return self.parameters["model"]["source_frame"]

    @property
    def normalized_determinant(self):
        """Dimensionless normalized determinants in mediator order."""
        return np.exp(self.log_determinants)

    @property
    def complement(self):
        """One minus each normalized determinant."""
        return -np.expm1(self.log_determinants)

    def _digest(self):
        settings = {k: v for k, v in self.parameters.items() if k != "digest"}
        return numeric_digest(
            [settings, self.attribution],
            {f.name: getattr(self, f.name) for f in self._numeric_fields()},
        )

    def _check_archive(self):
        fixed = atom_axis(self.fixed_atoms)
        mediators = atom_axis(self.mediator_atoms)
        model = self.parameters.get("model")
        if (
            len(fixed) not in (2, 3)
            or np.isin(fixed, mediators).any()
            or self.log_determinants.shape != mediators.shape
            or self.log_determinants.dtype.kind != "f"
            or not np.isfinite(self.log_determinants).all()
            or np.any(self.log_determinants > 0)
            or self.parameters.get("anchor_atom") != fixed[0]
            or self.parameters.get("n_modes") != "all"
            or not isinstance(model, dict)
            or model.get("type") not in ("GaussianNetworkModel", "ReducedNetwork")
            or model.get("boundary") != "isolated"
            or model.get("spectrum") != "complete"
            or type(model.get("source_frame")) is not int
            or model["source_frame"] < 0
            or not isinstance(model.get("node_map"), dict)
            or not np.isin(
                np.concatenate((fixed, mediators)),
                atom_axis(model["node_map"].get("atom_index")),
            ).all()
            or self.attribution.get("operation") != "scan_anchored_fluctuations"
            or self.parameters.get("digest") != self._digest()
        ):
            invalid(
                "path",
                "an unchanged anchored scan over disjoint fixed and mediator atoms",
            )

    def save(self, path):
        """Write a checked numerical archive of the complete scan."""
        self._check_archive()
        super().save(path)


def _scan_logs(factors, fixed, mediators):
    # Reuse the small fixed block and bound the additional spectral workspace.
    basis = factors[fixed[1:]] - factors[fixed[0]]
    gram = np.empty((len(fixed), len(fixed)))
    gram[:-1, :-1] = basis @ basis.T
    logs = np.empty(len(mediators))
    for start in range(0, len(mediators), 64):
        relative = factors[mediators[start : start + 64]] - factors[fixed[0]]
        cross = relative @ basis.T
        squared = np.einsum("ij,ij->i", relative, relative)
        for i, (row, diagonal) in enumerate(zip(cross, squared, strict=True), start):
            gram[-1, :-1] = gram[:-1, -1] = row
            gram[-1, -1] = diagonal
            logs[i] = _log_volume(gram)
    if not np.isfinite(logs).all():
        raise InvalidSpectrumError(
            extra={"model": "GNM", "reason": "unresolved anchored scan determinant"}
        )
    return logs


@signal(tags=["enm", "fluctuations"])
@arg_digest()
def scan_anchored_fluctuations(model, nodes, *, other_nodes=None, dense_memory_mib=256):
    """Evaluate anchored triples or quartets over possible final nodes.

    Parameters
    ----------
    model : GaussianNetworkModel or ReducedNetwork
        Connected isolated scalar network or its statically relaxed reduction.
    nodes : list of int, numpy.ndarray or str
        Two or three fixed model positions, anchor first. A MolSysMT
        expression resolves in model order. Use positions to set the order.
    other_nodes : list of int, numpy.ndarray, str or None, default=None
        Distinct mediator positions or a selection disjoint from the fixed
        group. The default scans all remaining nodes in model order.
    dense_memory_mib : float, default=256
        Dense spectrum workspace budget.

    Returns
    -------
    AnchoredFluctuationScan
        Ordered original atoms, normalized determinants and complements.

    Notes
    -----
    Every value equals the normalized determinant from
    ``anchored_fluctuations`` after appending one mediator to the fixed group
    (Senguler Ciftci and Erman, doi:10.1002/prot.70188). One complete
    spectrum serves all candidates. The scan does not infer causal mediation.

    Examples
    --------
    Scan quartets anchored at model position 3.

    .. code-block:: python

        scan = enm.scan_anchored_fluctuations(model, [3, 5, 6])
        print(scan.mediator_atoms, scan.normalized_determinant)
    """
    _check_scalar(model)
    fixed = model._axis(nodes)
    if len(fixed) not in (2, 3):
        invalid("nodes", "two or three fixed model nodes, anchor first")
    mediators = model._axis(other_nodes, "other_nodes")
    if other_nodes is None:
        mediators = mediators[~np.isin(mediators, fixed)]
    if not len(mediators) or np.isin(mediators, fixed).any():
        invalid(
            "other_nodes",
            "at least one mediator outside the fixed group and no overlap",
        )
    with _without_tracking():
        solved = copy(model)
        solved.solve_modes("all", dense_memory_mib=dense_memory_mib)
        factors, _ = solved._spectral_factors()
        logs = _scan_logs(factors, fixed, mediators)
        atoms = solved.atom_indices[fixed]
        params = dict(
            model=solved._model_metadata(), anchor_atom=int(atoms[0]), n_modes="all"
        )
    result = AnchoredFluctuationScan(
        atoms,
        solved.atom_indices[mediators],
        logs,
        params,
        record(
            "scan_anchored_fluctuations", [*solved._citations(), "laplacian_minors"]
        ),
    )
    params["digest"] = result._digest()
    return result


def _checked_scan(value, name):
    if isinstance(value, (str, PathLike)):
        return AnchoredFluctuationScan.load(value)
    if not isinstance(value, AnchoredFluctuationScan):
        invalid(name, "an AnchoredFluctuationScan or its archive path")
    value._check_archive()
    return value


def _scan_ranks(values):
    ordered = np.sort(values)
    return (
        1 + len(values) - np.searchsorted(ordered, values + 1e-12, side="right")
    ).tolist()


@signal(tags=["enm", "fluctuations"])
@arg_digest()
def compare_anchored_scans(reference, variant, *, atom_map=None):
    """Join two anchored scans and rank changes over shared mediators.

    Parameters
    ----------
    reference, variant : AnchoredFluctuationScan or path
        Checked scans with the same model type, cutoff and spring
        specification. Use the same physical preparation and verify the
        behavior of custom weight functions on both inputs.
    atom_map : mapping or None, default=None
        Partial bijection from original reference atoms to variant atoms.
        Include the anchor and every fixed atom. Omitting the map asserts
        identical atom identity and indexing across the full model axes.

    Returns
    -------
    dict
        Signed variant minus reference changes in normalized determinant,
        descending signed and absolute ranks, source digests and unmatched
        rows. Missing values and ranks are None.

    Notes
    -----
    The anchor is distinguished. The other fixed atoms may permute.
    Competition ranks count values larger by more than 1e-12. A change
    in the complementary convention has the opposite sign.

    Examples
    --------
    Compare a reference with a reindexed variant.

    .. code-block:: python

        comparison = enm.compare_anchored_scans(first, second, atom_map=mapping)
        print(comparison["shared"], comparison["rows"])
    """
    a = _checked_scan(reference, "reference")
    b = _checked_scan(variant, "variant")
    ma, mb = (s.parameters["model"] for s in (a, b))
    if any(ma[k] != mb[k] for k in ("type", "cutoff", "spring")):
        invalid("variant", "matching network type, cutoff and spring specification")
    mapping = atom_correspondence(
        atom_axis(ma["node_map"]["atom_index"]),
        atom_axis(mb["node_map"]["atom_index"]),
        atom_map,
    )
    fixed = [mapping.get(i) for i in a.fixed_atoms]
    if fixed[0] != b.fixed_atoms[0] or set(fixed[1:]) != set(b.fixed_atoms[1:]):
        invalid("atom_map", "a shared anchor and the same remaining fixed atoms")
    right = dict(
        zip(b.mediator_atoms.tolist(), b.normalized_determinant.tolist(), strict=True)
    )
    rows = []
    for i, x in zip(
        a.mediator_atoms.tolist(), a.normalized_determinant.tolist(), strict=True
    ):
        j = mapping.get(i)
        y = right.pop(j, None)
        rows.append(
            dict(
                reference_atom=i,
                variant_atom=j if y is not None else None,
                reference=x,
                variant=y,
                delta=None if y is None else y - x,
            )
        )
    rows.extend(
        dict(reference_atom=None, variant_atom=j, reference=None, variant=y, delta=None)
        for j, y in right.items()
    )
    shared = [r for r in rows if r["delta"] is not None]
    values = np.array([r["delta"] for r in shared])
    for row in rows:
        row.update(signed_rank=None, absolute_rank=None)
    for row, signed, absolute in zip(
        shared, _scan_ranks(values), _scan_ranks(np.abs(values)), strict=True
    ):
        row.update(signed_rank=signed, absolute_rank=absolute)
    return dict(
        reference_digest=a.parameters["digest"],
        variant_digest=b.parameters["digest"],
        fixed_pairs=list(zip(a.fixed_atoms.tolist(), fixed, strict=True)),
        direction="variant minus reference",
        shared=len(shared),
        rows=rows,
    )
