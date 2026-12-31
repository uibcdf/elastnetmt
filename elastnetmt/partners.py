"""Compare receptor mechanics at fixed geometry after removing one partner."""

from copy import copy
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import invalid
from ._private.network_analysis import (
    PerturbationResponse,
    _prs_profiles,
    write_result_archive,
)
from ._private.smonitor import (
    ArgumentError,
    DegenerateNetworkError,
    InvalidSpectrumError,
)
from .model import AnisotropicNetworkModel, GaussianNetworkModel

_CONTEXTS = ("without_partner", "with_partner")
_UNITS = {"raw": "model response units", "normalized": "dimensionless"}


def _comparison_axes(receptor, partner, sources, receivers, n_modes, normalize):
    """Keep the intervention identifiable when a user saves just one PRS."""
    return dict(
        receptor_atoms=receptor.tolist(),
        partner_atoms=partner.tolist(),
        source_atoms=sources.tolist(),
        receiver_atoms=receivers.tolist(),
        n_modes=n_modes,
        normalized=normalize,
    )


def _response_info(response):
    return dict(
        n_modes=response.n_modes,
        total_modes=response.total_modes,
        attribution=response.attribution,
        model=response.metadata,
    )


def _restore_response(info, raw, matrix, sources, receivers, normalized):
    if (
        not isinstance(info, dict)
        or not isinstance(info.get("model"), dict)
        or not isinstance(info.get("attribution"), dict)
        or matrix.shape != (len(sources), len(receivers))
        or matrix.dtype.kind != "f"
    ):
        invalid("path", "paired PRS arrays and their original metadata")
    effectiveness, sensitivity = _prs_profiles(matrix, sources, receivers)
    return PerturbationResponse(
        raw=raw,
        matrix=matrix,
        source_atoms=sources,
        receiver_atoms=receivers,
        effectiveness=effectiveness,
        sensitivity=sensitivity,
        n_modes=info.get("n_modes"),
        total_modes=info.get("total_modes"),
        normalized=normalized,
        attribution=info["attribution"],
        metadata=info["model"],
    )


@dataclass(frozen=True)
class PartnerResponse:
    """Two perturbation responses on the same receptor at fixed coordinates.

    ``without_partner`` retains all nodes except the selected partner.
    ``with_partner`` uses the complete model. Each is a standard
    `PerturbationResponse` usable for paired comparisons across settings.
    Atom axes refer to the original molecular system. The requested
    ``n_modes`` applies to each network independently.
    """

    receptor_atoms: np.ndarray
    partner_atoms: np.ndarray
    without_partner: PerturbationResponse
    with_partner: PerturbationResponse
    n_modes: int | str
    attribution: dict

    _schema = "elastnetmt.partner_response@1"
    _fields = (
        "receptor_atoms",
        "partner_atoms",
        "source_atoms",
        "receiver_atoms",
        *(c + suffix for c in _CONTEXTS for suffix in ("_raw", "_matrix")),
    )

    @property
    def structure_index(self):
        """Original structure index used for both networks."""
        return self.with_partner.metadata["source_frame"]

    @property
    def background_atoms(self):
        """Other original atoms kept as mobile nodes in both networks."""
        kept = np.asarray(self.without_partner.metadata["node_map"]["atom_index"])
        return kept[~np.isin(kept, self.receptor_atoms)]

    @property
    def source_atoms(self):
        """Original atom indices in response row order."""
        return self.with_partner.source_atoms

    @property
    def receiver_atoms(self):
        """Original atom indices in response column order."""
        return self.with_partner.receiver_atoms

    @property
    def delta(self):
        """With minus without partner, on the selected source and receiver axes."""
        return self.with_partner.matrix - self.without_partner.matrix

    @property
    def delta_sensitivity(self):
        """Mean paired change by receiver, excluding self and undefined pairs."""
        return _prs_profiles(self.delta, self.source_atoms, self.receiver_atoms)[1]

    @property
    def paired_counts(self):
        """Number of finite, non-self changes contributing to each receiver."""
        eligible = self.source_atoms[:, None] != self.receiver_atoms
        return (eligible & np.isfinite(self.delta)).sum(axis=0)

    def _check(self):
        """Verify the signed comparison and both original PRS contexts."""
        receptor = atom_axis(self.receptor_atoms)
        partner = atom_axis(self.partner_atoms)
        full = self.with_partner
        retained = self.without_partner
        if (
            (
                self.n_modes != "all"
                and (type(self.n_modes) is not int or self.n_modes < 1)
            )
            or not isinstance(self.attribution, dict)
            or not np.isin(self.source_atoms, receptor).all()
            or not np.isin(self.receiver_atoms, receptor).all()
        ):
            invalid(
                "path", "valid partner comparison axes, mode request and attribution"
            )
        axes = {}
        comparison = _comparison_axes(
            receptor,
            partner,
            self.source_atoms,
            self.receiver_atoms,
            self.n_modes,
            full.normalized,
        )
        for name in _CONTEXTS:
            response = getattr(self, name)
            response._check_arrays()
            meta = response.metadata
            if meta.get("units") != "normalized spring units":
                invalid("path", "model response units from normalized spring units")
            cutoff = meta.get("cutoff")
            if cutoff != {"kind": "all_pairs"} and (
                not isinstance(cutoff, dict)
                or cutoff.get("unit") != "nm"
                or type(cutoff.get("value")) not in (int, float)
                or not np.isfinite(cutoff["value"])
                or cutoff["value"] <= 0
            ):
                invalid("path", "a positive finite cutoff in nm or all pairs")
            axes[name] = atom_axis(meta.get("node_map", {}).get("atom_index"))
            n = len(axes[name])
            available = (
                n - 1 if meta.get("type") == "GaussianNetworkModel" else 3 * n - 6
            )
            if (
                meta.get("response_context") != name
                or meta.get("partner_comparison") != comparison
                or meta.get("boundary") != "isolated"
                or type(meta.get("source_frame")) is not int
                or meta["source_frame"] < 0
                or meta.get("type")
                not in ("GaussianNetworkModel", "AnisotropicNetworkModel")
                or not isinstance(response.normalized, bool)
                or response.normalized != full.normalized
                or not np.array_equal(response.source_atoms, self.source_atoms)
                or not np.array_equal(response.receiver_atoms, self.receiver_atoms)
                or type(response.total_modes) is not int
                or response.total_modes != available
                or type(response.n_modes) is not int
                or not 0 < response.n_modes <= response.total_modes
                or response.n_modes
                != (response.total_modes if self.n_modes == "all" else self.n_modes)
                or np.any(response.matrix < 0)
                or (
                    not response.normalized
                    and not np.array_equal(response.matrix, response.raw)
                )
            ):
                invalid(
                    "path", "consistent PRS contexts, mode windows and normalization"
                )
        whole = axes["with_partner"]
        kept = axes["without_partner"]
        if (
            not np.isin(partner, whole).all()
            or not np.isin(receptor, kept).all()
            or not np.array_equal(kept, whole[~np.isin(whole, partner)])
            or any(
                key not in full.metadata
                or full.metadata[key] != retained.metadata.get(key)
                for key in (
                    "type",
                    "source_frame",
                    "source_chemical_state_index",
                    "cutoff",
                    "spring",
                    "units",
                )
            )
        ):
            invalid("path", "the same prepared network with only the partner removed")

    def save(self, path):
        """Save both responses, source identities and original credits to a new NPZ."""
        arrays, meta = self._archive_data()
        write_result_archive(path, meta, **arrays)

    def _archive_data(self):
        """Use the same native fields for standalone and nested responses."""
        self._check()
        arrays = dict(
            receptor_atoms=self.receptor_atoms,
            partner_atoms=self.partner_atoms,
            source_atoms=self.source_atoms,
            receiver_atoms=self.receiver_atoms,
        )
        meta = dict(
            schema=self._schema,
            n_modes=self.n_modes,
            attribution=self.attribution,
            normalized=self.with_partner.normalized,
            units=_UNITS,
        )
        for name in _CONTEXTS:
            response = getattr(self, name)
            meta[name] = _response_info(response)
            arrays[name + "_raw"] = response.raw
            arrays[name + "_matrix"] = response.matrix
        return arrays, meta

    @classmethod
    def load(cls, path):
        """Restore the two PRS results without solving a model or tracking new uses."""
        return cls._from_archive(*read_numeric_archive(path, cls._schema, cls._fields))

    @classmethod
    def _from_archive(cls, arrays, meta):
        if not isinstance(meta, dict) or meta.get("schema") != cls._schema:
            invalid("path", "a partner response with its original schema")
        if meta.get("units") != _UNITS or not isinstance(meta.get("normalized"), bool):
            invalid("path", "the recorded raw and normalized response conventions")
        sources = atom_axis(arrays["source_atoms"])
        receivers = atom_axis(arrays["receiver_atoms"])
        results = {}
        for name in _CONTEXTS:
            results[name] = _restore_response(
                meta.get(name),
                arrays[name + "_raw"],
                arrays[name + "_matrix"],
                sources,
                receivers,
                meta["normalized"],
            )
        result = cls(
            receptor_atoms=arrays["receptor_atoms"],
            partner_atoms=arrays["partner_atoms"],
            n_modes=meta.get("n_modes"),
            attribution=meta.get("attribution"),
            **results,
        )
        result._check()
        return result


def _receptor_axis(model, receptor, selection, name):
    """Integer axes index the receptor. Expressions intersect in receptor order."""
    if selection is None:
        return np.arange(len(receptor))
    axis = model._axis(selection, name)
    if isinstance(selection, str):
        axis = np.flatnonzero(np.isin(receptor, axis))
    if not len(axis) or np.any(axis >= len(receptor)):
        invalid(name, "a nonempty selection on the ordered receptor axis")
    return axis


@signal(tags=["enm", "response", "partner"])
@arg_digest()
def compare_partner_response(
    model,
    receptor,
    partner,
    *,
    sources=None,
    receivers=None,
    n_modes="all",
    normalize=True,
    dense_memory_mib=256,
    skip_digestion=False,
):
    """Measure the effect of one mobile partner on receptor perturbation responses.

    The input network is the complex. Delete only the partner nodes and
    their incident springs to form the paired control. All remaining nodes
    keep their prepared coordinates and weights. Other components stay
    mobile in both calculations.

    Parameters
    ----------
    model : GaussianNetworkModel or AnisotropicNetworkModel
        A nonperiodic central-spring GNM or ANM containing both selections.
    receptor, partner : str, int, list of int or numpy.ndarray
        Disjoint MolSysMT selections or distinct zero-based model positions.
        Include the partner explicitly when constructing the model.
    sources, receivers : str, int, list of int or numpy.ndarray, optional
        Positions on the ordered receptor axis or MolSysMT selections
        intersected with that axis. Both default to the whole receptor.
    n_modes : int or "all", default="all"
        Positive mode count per network, or "all" for both full spectra.
        Each window must include its entire terminal cluster.
    normalize : bool, default=True
        Divide each PRS row by its self-response in that condition.
        Set to False for raw responses in common model units.
    dense_memory_mib : float, default=256
        Dense workspace estimate limit for each call to ``solve_modes``.
    skip_digestion : bool, default=False
        Reserved for internal calls with validated arguments.

    Returns
    -------
    PartnerResponse
        Paired PRS results with signed changes in the direction of adding
        the partner. A receiver with no finite non-self pairs has zero
        support and NaN mean change.

    Raises
    ------
    elastnetmt.ArgumentError
        A selection is empty, the components overlap, or a requested
        mode window or solver budget is invalid.
    elastnetmt.DegenerateNetworkError
        Either network contains extra unconstrained motions.
    elastnetmt.InvalidSpectrumError
        A solver cannot certify the requested spectrum.

    Notes
    -----
    The control uses the bound geometry. Changes include the effect of the
    rigid-motion reference of each network. Binding affinity and
    functional effects require independent evidence.

    Examples
    --------
    For a prepared model of a complex with protein chains A and B, keep
    the cofactors outside the two selections in both conditions.

    .. code-block:: python

        pair = enm.compare_partner_response(
            model,
            receptor='chain_id=="A" and group_type=="amino acid"',
            partner='chain_id=="B" and group_type=="amino acid"',
        )
        print(pair.receiver_atoms, pair.delta_sensitivity)
    """
    result, _ = _mobile_response(
        model,
        receptor,
        partner,
        sources,
        receivers,
        n_modes,
        normalize,
        dense_memory_mib,
    )
    return result


def _solve_response(
    network, sources, receivers, context, n_modes, normalize, dense_memory_mib
):
    """Solve one context on its own node axis and identify the actual solver."""
    try:
        window = network.solve_modes(n_modes, dense_memory_mib=dense_memory_mib)
        response = window.perturbation_response(sources, receivers, normalize=normalize)
    except (ArgumentError, DegenerateNetworkError, InvalidSpectrumError) as exc:
        exc.add_note(f"Partner PRS context: {context}")
        raise
    response.metadata["response_context"] = context
    return response, window._citations()


def _partner_axes(model, receptor, partner):
    """Resolve the original model axes and the complete partner deletion."""
    if (
        type(model) not in (GaussianNetworkModel, AnisotropicNetworkModel)
        or model._network.periodic
    ):
        invalid("model", "a nonperiodic central-spring GNM or ANM")
    receptor = model._axis(receptor, "receptor")
    partner = model._axis(partner, "partner")
    if np.isin(receptor, partner).any():
        invalid("partner", "nodes disjoint from the receptor")
    keep = np.flatnonzero(~np.isin(np.arange(model.n_nodes), partner))
    if len(keep) < model._minimum_nodes:
        invalid("partner", f"at least {model._minimum_nodes} nodes after removal")
    return receptor, partner, keep


def _mobile_response(
    model, receptor, partner, sources, receivers, n_modes, normalize, dense_memory_mib
):
    """Build the native pair and return the method keys for enclosing operations."""
    receptor, partner, keep = _partner_axes(model, receptor, partner)
    source = _receptor_axis(model, receptor, sources, "sources")
    receiver = _receptor_axis(model, receptor, receivers, "receivers")
    receptor_atoms = model.atom_indices[receptor]
    partner_atoms = model.atom_indices[partner]
    controls = (
        (
            "without_partner",
            model._isolated_subgraph(keep),
            np.searchsorted(keep, receptor),
        ),
        ("with_partner", copy(model), receptor),
    )
    results = {}
    methods = {}
    with _without_tracking():
        for name, network, axis in controls:
            response, methods[name] = _solve_response(
                network,
                axis[source],
                axis[receiver],
                name,
                n_modes,
                normalize,
                dense_memory_mib,
            )
            response.metadata["partner_comparison"] = _comparison_axes(
                receptor_atoms,
                partner_atoms,
                receptor_atoms[source],
                receptor_atoms[receiver],
                n_modes,
                normalize,
            )
            results[name] = response
    pair = PartnerResponse(
        receptor_atoms=receptor_atoms,
        partner_atoms=partner_atoms,
        n_modes=n_modes,
        attribution=record(
            "compare_partner_response",
            [
                *methods["without_partner"],
                *methods["with_partner"],
                "PRS",
                f"molsysmt:{msm.__version__}",
            ],
        ),
        **results,
    )
    return pair, methods
