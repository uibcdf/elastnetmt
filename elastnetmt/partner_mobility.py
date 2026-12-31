"""Receptor mean-square fluctuations before and after partner deletion."""

from copy import copy
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import NumericResultArchive, atom_axis, numeric_digest
from ._private.arguments import invalid
from ._pyunitwizard import puw
from .model import AnisotropicNetworkModel, GaussianNetworkModel
from .partners import _partner_axes


@dataclass(frozen=True)
class PartnerMobility(NumericResultArchive):
    """GNM diagonal fluctuations on the original, ordered receptor atoms.

    Raw profiles use each network's own mean. Centered profiles use the
    same receptor node mean in both conditions. All profiles use the
    dimensionless pseudoinverse of the normalized Kirchhoff matrix.
    """

    receptor_atoms: np.ndarray
    partner_atoms: np.ndarray
    without_partner: np.ndarray
    with_partner: np.ndarray
    centered_without_partner: np.ndarray
    centered_with_partner: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.partner_mobility@1"
    _units = {"fluctuations": "dimensionless"}

    @property
    def structure_index(self):
        """Input structure shared by the complex and deletion control."""
        return self.parameters["model"]["source_frame"]

    @property
    def background_atoms(self):
        """Original atoms retained in both graphs outside the receptor."""
        atoms = np.asarray(self.parameters["model"]["node_map"]["atom_index"])
        return atoms[
            ~np.isin(atoms, np.concatenate((self.receptor_atoms, self.partner_atoms)))
        ]

    @property
    def delta(self):
        """Raw change on adding the partner, with each graph's own origin."""
        return self.with_partner - self.without_partner

    @property
    def centered_delta(self):
        """Change on adding the partner relative to the common receptor mean."""
        return self.centered_with_partner - self.centered_without_partner

    @property
    def origin_contribution(self):
        """Difference between the raw and receptor-centered changes."""
        return self.delta - self.centered_delta

    @property
    def translation_variance_delta(self):
        """Change in variance of the unweighted receptor mean displacement.

        In either graph write each displacement as the mean plus a
        residual. The mean of the residuals vanishes in every mode, so
        averaging the raw minus centered variances cancels the cross term.
        """
        return float(self.origin_contribution.mean())

    @property
    def translation_cross_delta(self):
        """Change in twice the site residual's covariance with the receptor mean."""
        return self.origin_contribution - self.translation_variance_delta

    @property
    def trace_share_delta(self):
        """Change in each site's share of the raw receptor trace, summing to zero."""
        return (
            self.with_partner / self.with_partner.sum()
            - self.without_partner / self.without_partner.sum()
        )

    @property
    def internal_delta(self):
        """Change after projecting out rigid motions on the selected receptor."""
        return self.centered_delta

    def _profile_names(self):
        return (
            "without_partner",
            "with_partner",
            "centered_without_partner",
            "centered_with_partner",
            "delta",
            "centered_delta",
            "origin_contribution",
            "translation_cross_delta",
            "trace_share_delta",
            "internal_delta",
        )

    def rows(self):
        """Yield the two comparisons and their difference per original receptor atom."""
        names = self._profile_names()
        arrays = [getattr(self, name) for name in names]
        variance = self.translation_variance_delta
        for i, atom in enumerate(self.receptor_atoms):
            yield dict(
                atom_index=int(atom),
                translation_variance_delta=variance,
                **{k: float(v[i]) for k, v in zip(names, arrays, strict=True)},
            )

    def _digest(self):
        arrays = {f.name: getattr(self, f.name) for f in self._numeric_fields()}
        metadata = {k: v for k, v in self.parameters.items() if k != "digest"}
        return numeric_digest([metadata, self.attribution], arrays)

    _network_type = "GaussianNetworkModel"

    def _check_archive(self):
        receptor, partner = (
            atom_axis(self.receptor_atoms),
            atom_axis(self.partner_atoms),
        )
        model = self.parameters.get("model")
        if (
            not isinstance(model, dict)
            or model.get("type") != self._network_type
            or model.get("boundary") != "isolated"
            or not isinstance(model.get("node_map"), dict)
            or type(model.get("source_frame")) is not int
            or model["source_frame"] < 0
            or self.parameters.get("n_modes") != "all"
            or self.parameters.get("centering") != "unweighted_receptor_mean"
            or self.attribution.get("operation") != "compare_partner_mobility"
        ):
            invalid(
                "path", "the complete isolated model and partner comparison provenance"
            )
        atoms = atom_axis(model["node_map"].get("atom_index"))
        if (
            len(receptor) < 2
            or np.isin(receptor, partner).any()
            or not np.isin(np.concatenate((receptor, partner)), atoms).all()
        ):
            invalid("path", "disjoint original receptor and partner atoms")
        for array in (
            self.without_partner,
            self.with_partner,
            self.centered_without_partner,
            self.centered_with_partner,
        ):
            if (
                array.shape != receptor.shape
                or array.dtype.kind != "f"
                or not np.isfinite(array).all()
                or np.any(array < 0)
            ):
                invalid(
                    "path", "finite nonnegative fluctuations for each receptor atom"
                )
        if any(
            values.sum() <= 0 for values in (self.with_partner, self.without_partner)
        ):
            invalid("path", "positive raw receptor traces")
        if self.parameters.get("digest") != self._digest():
            invalid("path", "unchanged partner mobility profiles and settings")

    def save(self, path):
        """Write a checked numerical archive including both reference conventions."""
        self._check_archive()
        super().save(path)


@dataclass(frozen=True)
class CartesianPartnerMobility(PartnerMobility):
    """ANM site traces with translations and infinitesimal rotations removed.

    The centered profiles remove translations only. The internal profiles
    remove a six-dimensional rigid field fitted on the same ordered
    receptor in both conditions. Each site contributes the trace of its
    three-by-three covariance block.
    """

    internal_without_partner: np.ndarray
    internal_with_partner: np.ndarray

    _schema = "elastnetmt.cartesian_partner_mobility@1"
    _network_type = "AnisotropicNetworkModel"

    @property
    def internal_delta(self):
        """Complex minus deletion after a common receptor rigid-motion fit."""
        return self.internal_with_partner - self.internal_without_partner

    @property
    def rotation_contribution(self):
        """Effect of the rotational fit, including site-specific cross terms."""
        return self.centered_delta - self.internal_delta

    def _profile_names(self):
        return (
            *super()._profile_names(),
            "internal_without_partner",
            "internal_with_partner",
            "rotation_contribution",
        )

    def _check_archive(self):
        super()._check_archive()
        if (
            len(self.receptor_atoms) < 3
            or self.parameters.get("alignment") != "unweighted_receptor_rigid_fit"
        ):
            invalid("path", "a receptor with a recorded six-dimensional rigid fit")
        for values in (self.internal_without_partner, self.internal_with_partner):
            if (
                values.shape != self.receptor_atoms.shape
                or values.dtype.kind != "f"
                or not np.isfinite(values).all()
                or (values < 0).any()
            ):
                invalid("path", "finite nonnegative internal ANM traces per site")


def _profiles(network, axis, budget):
    network.solve_modes("all", dense_memory_mib=budget)
    factors, _ = network._spectral_factors()
    dim = network._components
    selected = np.ascontiguousarray(factors.reshape(network.n_nodes, dim, -1)[axis])
    raw = np.einsum("ijk,ijk->i", selected, selected)
    selected -= selected.mean(axis=0)
    centered = np.einsum("ijk,ijk->i", selected, selected)
    if dim == 1:
        return raw, centered, None
    from .torsion import _rigid_basis

    rigid, _, _ = _rigid_basis(network._coordinates()[axis], np.ones(len(axis)))
    flat = selected.reshape(3 * len(axis), -1)
    flat -= rigid @ (rigid.T @ flat)
    return raw, centered, np.einsum("ijk,ijk->i", selected, selected)


@signal(tags=["enm", "partner", "fluctuations"])
@arg_digest()
def compare_partner_mobility(model, receptor, partner, *, dense_memory_mib=256):
    """Compare GNM or Cartesian ANM mobility with and without a mobile partner.

    Parameters
    ----------
    model : GaussianNetworkModel or AnisotropicNetworkModel
        A prepared, connected, nonperiodic complex. The deletion control
        retains all other nodes, coordinates and pair stiffnesses.
    receptor, partner : str, list of int or numpy.ndarray
        Disjoint MolSysMT expressions or positions on the prepared model.
        Select at least two GNM or three noncollinear ANM receptor nodes.
        The unweighted receptor mean defines the common origin.
        Background nodes retain their dynamics.
    dense_memory_mib : float, default=256
        Dense workspace limit for each complete spectrum.

    Returns
    -------
    PartnerMobility or CartesianPartnerMobility
        Mean-square fluctuations on the receptor axis and signed changes
        upon partner addition in normalized model units.

    Notes
    -----
    The raw contrast follows the question studied by Kumar and Jernigan
    (2021, doi:10.3389/fmolb.2021.733148). For their ligand representation
    select protein Cα atoms and ligand atoms with equal springs at 7.5 Å.
    The caller controls all node choices and weights. The centered contrast
    removes each mode's mean over the receptor before squaring. In a fixed
    graph with positive springs the internal change is nonpositive up to
    numerical error. In ANM, translation removal alone leaves rotations.
    Use the internal profiles for a six-dimensional rigid fit in both
    graphs. A raw increase alone cannot establish local softening.
    Neither comparison estimates affinity or measures a separately relaxed
    apo structure.

    Examples
    --------
    For a prepared protein and glucose model, compare the two origins.

    .. code-block:: python

        pair = enm.compare_partner_mobility(
            model, receptor='atom_name=="CA"', partner='group_name=="GLC"'
        )
        print(pair.delta, pair.centered_delta)
    """
    if type(model) not in (GaussianNetworkModel, AnisotropicNetworkModel):
        invalid("model", "a nonperiodic central-spring GNM or ANM")
    receptor, partner, keep = _partner_axes(model, receptor, partner)
    cartesian = type(model) is AnisotropicNetworkModel
    if len(receptor) < (3 if cartesian else 2):
        invalid("receptor", "two GNM or three noncollinear ANM nodes")
    with _without_tracking():
        control = model._isolated_subgraph(keep)
        without, base, internal_base = _profiles(
            control, np.searchsorted(keep, receptor), dense_memory_mib
        )
        complex_model = copy(model)
        full, common, internal_full = _profiles(
            complex_model, receptor, dense_memory_mib
        )
        parameters = dict(
            model=complex_model._model_metadata(),
            n_modes="all",
            control_solver=control.solver_used,
            centering="unweighted_receptor_mean",
        )
    extra = {}
    if cartesian:
        parameters["alignment"] = "unweighted_receptor_rigid_fit"
        extra = dict(
            internal_without_partner=internal_base, internal_with_partner=internal_full
        )
    result_class = CartesianPartnerMobility if cartesian else PartnerMobility
    result = result_class(
        model.atom_indices[receptor],
        model.atom_indices[partner],
        without,
        full,
        base,
        common,
        parameters,
        record(
            "compare_partner_mobility",
            [
                *complex_model._citations(),
                *control._citations(),
                *([] if cartesian else ["ligand_mobility"]),
                f"molsysmt:{msm.__version__}",
            ],
        ),
        **extra,
    )
    parameters["digest"] = result._digest()
    return result


def _site_distances(model, site):
    """Compute minimum site distances in bounded blocks on the prepared axis."""
    order = np.argsort(model.atom_indices)
    atoms = model.atom_indices[order]
    xyz = msm.get(
        model.molecular_system, selection=atoms, structure_indices=0, coordinates=True
    )
    if not np.allclose(
        puw.get_value(xyz, to_unit="nm")[0],
        model._coordinates()[order],
        atol=1e-12,
        rtol=0,
    ):
        invalid("model", "an unchanged molecular structure on the prepared node axis")
    target = np.sort(model.atom_indices[site])
    distances = np.empty(len(order))
    block = max(1, 65536 // len(site))
    for start in range(0, len(order), block):
        indices = order[start : start + block]
        values = msm.structure.get_distances(
            model.molecular_system,
            selection=model.atom_indices[indices],
            selection_2=target,
            structure_indices=0,
            pbc=False,
            parallel=False,
        )
        distances[indices] = np.min(puw.get_value(values, to_unit="nm")[0], axis=1)
    return distances


@signal(tags=["enm", "partner", "controls"])
@arg_digest()
def match_reporter_controls(
    model,
    site_nodes,
    reporter_nodes,
    *,
    distance_tolerance,
    degree_tolerance=0,
    control_nodes=None,
):
    """Find every control matching each reporter's distance to a site and degree.

    Parameters
    ----------
    model : GaussianNetworkModel or AnisotropicNetworkModel
        Isolated prepared network defining the geometry and graph. Use a
        receptor-only model to select controls before adding a partner.
    site_nodes, reporter_nodes : str, list of int or numpy.ndarray
        Disjoint MolSysMT selections or positions on the model node axis.
    distance_tolerance : str or quantity
        Maximum difference in closest distance to any site node.
    degree_tolerance : int, default=0
        Maximum difference in number of incident positive springs.
    control_nodes : str, list of int, numpy.ndarray or None, default=None
        Eligible pool. All site and reporter nodes are always excluded.

    Returns
    -------
    dict
        Original atom indices, graph degrees and distances in nm with
        ordered matches for each reporter. Empty lists flag missing controls.

    Notes
    -----
    Matching uses neither the observed mobility nor any random draws.
    Controls can be shared between reporters. Define independent sampling
    units separately before statistical inference.

    Examples
    --------
    Match two reporters on a receptor network.

    .. code-block:: python

        controls = enm.match_reporter_controls(
            model, [0, 1], [5, 6], distance_tolerance="2 angstrom", degree_tolerance=1
        )
    """
    if (
        type(model) not in (GaussianNetworkModel, AnisotropicNetworkModel)
        or model._network.periodic
    ):
        invalid("model", "a nonperiodic GNM or ANM")
    site = model._axis(site_nodes, "site_nodes")
    reporters = model._axis(reporter_nodes, "reporter_nodes")
    if np.isin(site, reporters).any():
        invalid("reporter_nodes", "reporters outside the site")
    pool = model._axis(control_nodes, "control_nodes")
    pool = pool[~np.isin(pool, np.concatenate((site, reporters)))]
    pool = pool[np.argsort(model.atom_indices[pool])]
    limit = float(puw.get_value(distance_tolerance, to_unit="nm"))
    degrees = np.bincount(model._network.edges.ravel(), minlength=model.n_nodes)
    distances = _site_distances(model, site)

    def describe(i):
        return dict(
            atom_index=int(model.atom_indices[i]),
            degree=int(degrees[i]),
            distance_nm=float(distances[i]),
        )

    rows = []
    for i in reporters:
        eligible = (np.abs(distances[pool] - distances[i]) <= limit + 1e-12) & (
            np.abs(degrees[pool] - degrees[i]) <= degree_tolerance
        )
        rows.append(dict(**describe(i), controls=[describe(j) for j in pool[eligible]]))
    return dict(
        structure_index=int(model._input_structure_index),
        model=type(model).__name__,
        site_atoms=model.atom_indices[site].tolist(),
        control_atoms=model.atom_indices[pool].tolist(),
        distance_tolerance_nm=limit,
        degree_tolerance=degree_tolerance,
        reporters=rows,
        attribution=record(
            "match_reporter_controls",
            [*model._citations(), f"molsysmt:{msm.__version__}"],
        ),
    )
