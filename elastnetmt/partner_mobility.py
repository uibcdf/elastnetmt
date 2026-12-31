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
from .model import GaussianNetworkModel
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

    def rows(self):
        """Yield the two comparisons and their difference per original receptor atom."""
        names = (
            "without_partner",
            "with_partner",
            "centered_without_partner",
            "centered_with_partner",
            "delta",
            "centered_delta",
            "origin_contribution",
        )
        arrays = [getattr(self, name) for name in names]
        for i, atom in enumerate(self.receptor_atoms):
            yield dict(
                atom_index=int(atom),
                **{k: float(v[i]) for k, v in zip(names, arrays, strict=True)},
            )

    def _digest(self):
        arrays = {f.name: getattr(self, f.name) for f in self._numeric_fields()}
        metadata = {k: v for k, v in self.parameters.items() if k != "digest"}
        return numeric_digest([metadata, self.attribution], arrays)

    def _check_archive(self):
        receptor, partner = (
            atom_axis(self.receptor_atoms),
            atom_axis(self.partner_atoms),
        )
        model = self.parameters.get("model")
        if (
            not isinstance(model, dict)
            or model.get("type") != "GaussianNetworkModel"
            or model.get("boundary") != "isolated"
            or not isinstance(model.get("node_map"), dict)
            or type(model.get("source_frame")) is not int
            or model["source_frame"] < 0
            or self.parameters.get("n_modes") != "all"
            or self.attribution.get("operation") != "compare_partner_mobility"
        ):
            invalid(
                "path", "the complete isolated GNM and partner comparison provenance"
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
        if self.parameters.get("digest") != self._digest():
            invalid("path", "unchanged partner mobility profiles and settings")

    def save(self, path):
        """Write a checked numerical archive including both reference conventions."""
        self._check_archive()
        super().save(path)


def _profiles(network, axis, budget):
    network.solve_modes("all", dense_memory_mib=budget)
    factors, _ = network._spectral_factors()
    # H C H = (H F) (H F)^T for C = F F^T and H = I - 11^T / n.
    selected = factors[axis]
    raw = np.einsum("ij,ij->i", selected, selected)
    selected -= selected.mean(axis=0)
    return raw, np.einsum("ij,ij->i", selected, selected)


@signal(tags=["enm", "partner", "fluctuations"])
@arg_digest()
def compare_partner_mobility(model, receptor, partner, *, dense_memory_mib=256):
    """Compare GNM fluctuations with mobile partner nodes and after their deletion.

    Parameters
    ----------
    model : GaussianNetworkModel
        A prepared, connected, nonperiodic complex. The deletion control
        retains all other nodes, coordinates and pair stiffnesses.
    receptor, partner : str, list of int or numpy.ndarray
        Disjoint MolSysMT expressions or positions on the prepared model.
        Select at least two receptor nodes. Only their unweighted mean
        defines the common origin. Background nodes retain their dynamics.
    dense_memory_mib : float, default=256
        Dense workspace limit for each complete spectrum.

    Returns
    -------
    PartnerMobility
        Mean-square fluctuations on the receptor axis and signed changes
        upon partner addition in normalized model units.

    Notes
    -----
    The raw contrast follows the question studied by Kumar and Jernigan
    (2021, doi:10.3389/fmolb.2021.733148). For their ligand representation
    select protein Cα atoms and ligand atoms with equal springs at 7.5 Å.
    The caller controls all node choices and weights. The centered contrast
    removes each mode's mean over the receptor before squaring. In a fixed
    graph with positive springs the centered change is nonpositive up to
    numerical error. A raw increase alone cannot establish local softening.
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
    if type(model) is not GaussianNetworkModel:
        invalid("model", "a nonperiodic GaussianNetworkModel")
    receptor, partner, keep = _partner_axes(model, receptor, partner)
    if len(receptor) < 2:
        invalid("receptor", "at least two nodes for a common origin")
    with _without_tracking():
        control = model._isolated_subgraph(keep)
        without, base = _profiles(
            control, np.searchsorted(keep, receptor), dense_memory_mib
        )
        complex_model = copy(model)
        full, common = _profiles(complex_model, receptor, dense_memory_mib)
        parameters = dict(
            model=complex_model._model_metadata(),
            n_modes="all",
            control_solver=control.solver_used,
            centering="unweighted_receptor_mean",
        )
    result = PartnerMobility(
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
                "ligand_mobility",
                f"molsysmt:{msm.__version__}",
            ],
        ),
    )
    parameters["digest"] = result._digest()
    return result
