"""Compare explicit, reduced and locally reinforced models of a binding partner."""

from dataclasses import dataclass, replace

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import invalid
from ._private.contact_graph import check_graph
from ._private.contact_graph import graph_digest as _graph_digest
from ._private.network_analysis import (
    PerturbationResponse,
    _prs_profiles,
    write_result_archive,
)
from ._private.partner_stiffness import MAX_INTERFACE_SCALE, StiffnessTarget, matched
from .partners import (
    PartnerResponse,
    _comparison_axes,
    _mobile_response,
    _response_info,
    _restore_response,
    _solve_response,
)
from .springs import FootprintSpring


def _cross(edges, receptor, partner):
    return np.isin(edges, receptor).any(axis=1) & np.isin(edges, partner).any(axis=1)


def _interface_atoms(edges, receptor, partner):
    endpoints = edges[_cross(edges, receptor, partner)]
    return receptor[np.isin(receptor, endpoints)]


def _subset_atoms(model, selection, eligible, name):
    """Resolve a sub-selection of the already prepared partner or receptor."""
    atoms = model.atom_indices[model._axis(selection, name)]
    if isinstance(selection, str):
        atoms = atoms[np.isin(atoms, eligible)]
    if not len(atoms) or not np.isin(atoms, eligible).all():
        invalid(name, "a nonempty selection within the designated component")
    return atoms


def _graph(
    pair,
    edges,
    weights,
    name,
    selected,
    match,
    *,
    distances=None,
    increment=None,
    target=None,
    scale=None,
):
    """Apply the same edge intervention during calculation and archive inspection."""
    receptor, partner = pair.receptor_atoms, pair.partner_atoms
    if name == "explicit":
        return edges, weights, {}
    removed = np.setdiff1d(partner, selected) if name == "reduced" else partner
    keep = ~np.isin(edges, removed).any(axis=1)
    kept, values = edges[keep], weights[keep]
    if name == "control":
        return kept, values, {}

    total = (
        target
        if target is not None
        else float(weights[_cross(edges, receptor, partner)].sum())
    )
    info = dict(kind=name, original_partner_atoms=partner.tolist())
    if name == "reduced":
        cross = _cross(kept, receptor, selected)
        if target is not None:
            if (
                match
                or not cross.any()
                or type(scale) is not float
                or not 0 < scale <= MAX_INTERFACE_SCALE
            ):
                invalid(
                    "reduced_partner",
                    "a positive interface scale for the stiffness match",
                )
        elif match:
            current = float(values[cross].sum())
            if current <= 0:
                invalid(
                    "reduced_partner",
                    "a direct receptor contact to match interface weight",
                )
            scale = total / current
        else:
            scale = 1.0
        values[cross] *= scale
        info.update(match_interface_weight=match, interface_scale=scale)
    else:
        if total <= 0:
            invalid(
                "footprint", "a direct receptor interface with positive spring weight"
            )
        # Only transfer the FootprintSpring increment. Preserve every prepared
        # edge weight, including nonuniform receptor and background springs.
        local = np.isin(kept, selected).all(axis=1)
        if not local.any():
            invalid("footprint", "at least one existing edge within the receptor site")
        if distances is not None:
            # A baseline no larger than one increment avoids cancellation
            # when the site contains many edges. Only the increment is used.
            spring = FootprintSpring(
                atom_indices=selected, added_weight=total, base_scale=total / len(kept)
            )
            law = spring._prepare(receptor)
            assigned = law.weights(distances[keep], kept)
            increment = float(assigned[local][0] - spring.base_scale)
        if type(increment) is not float or not np.isclose(
            increment * int(local.sum()), total, rtol=1e-10, atol=0
        ):
            invalid(
                "footprint", "a representable increment on existing receptor contacts"
            )
        values[local] += increment
        if not np.isclose((values - weights[keep]).sum(), total, rtol=1e-10, atol=0):
            invalid(
                "footprint",
                "a representable increment relative to the prepared weights",
            )
        info.update(
            footprint_atoms=selected.tolist(),
            added_weight=total,
            added_per_edge=increment,
        )
    if not np.isfinite(values).all() or np.any(values <= 0):
        invalid(name, "finite positive spring weights")
    if target is not None:
        info.update(target_stiffness=target, graph_digest=_graph_digest(kept, values))
    return kept, values, info


def _reduced_pair(explicit, atoms, response, attribution):
    # The numerical control is shared, but its intervention labels belong
    # to the reduced partner when exported as a standalone PartnerResponse.
    control = explicit.without_partner
    metadata = dict(
        control.metadata, partner_comparison=response.metadata["partner_comparison"]
    )
    return replace(
        explicit,
        partner_atoms=atoms,
        with_partner=response,
        without_partner=replace(control, metadata=metadata),
        attribution=attribution,
    )


@dataclass(frozen=True)
class PartnerRepresentationComparison:
    """Matched partner responses on a shared deletion control.

    ``explicit`` and optional ``reduced`` are native partner responses.
    Optional ``footprint`` is a receptor perturbation response with extra
    weight on existing springs. Its graph contains no partner nodes.
    ``edges`` and ``weights`` describe the prepared complex in original
    atom indices and dimensionless spring weights. When matching relaxed
    stiffness, ``effective_stiffness`` maps each graph to its measured
    receptor half-trace increment in the same units. Otherwise it is None.
    """

    explicit: PartnerResponse
    reduced: PartnerResponse | None
    footprint: PerturbationResponse | None
    edges: np.ndarray
    weights: np.ndarray
    attribution: dict
    effective_stiffness: dict | None = None

    _schema = "elastnetmt.partner_representations@1"

    @property
    def control(self):
        """Unreinforced PRS with the entire partner removed."""
        return self.explicit.without_partner

    @property
    def structure_index(self):
        """Original structure from which every graph was prepared."""
        return self.explicit.structure_index

    @property
    def source_atoms(self):
        """Original receptor atom indices in row order."""
        return self.control.source_atoms

    @property
    def receiver_atoms(self):
        """Original receptor atom indices in column order."""
        return self.control.receiver_atoms

    @property
    def responses(self):
        """PRS by representation, excluding the shared control."""
        results = {"explicit": self.explicit.with_partner}
        if self.reduced is not None:
            results["reduced"] = self.reduced.with_partner
        if self.footprint is not None:
            results["footprint"] = self.footprint
        return results

    @property
    def footprint_atoms(self):
        """Original receptor atoms selected for reinforcement."""
        if self.footprint is None:
            return np.empty(0, dtype=np.int64)
        return atom_axis(
            self.footprint.metadata["partner_representation"]["footprint_atoms"]
        )

    @property
    def match_interface_weight(self):
        """Whether the reduced interface matches the original direct weight sum."""
        if self.reduced is None:
            return False
        return self.reduced.with_partner.metadata["partner_representation"][
            "match_interface_weight"
        ]

    @property
    def match_effective_stiffness(self):
        """Whether the receptor half-trace was matched after static relaxation."""
        return self.effective_stiffness is not None

    def contacts(self, representation):
        """Return original atom pairs and spring weights, once per undirected edge."""
        if not isinstance(representation, str) or representation not in (
            "control",
            *self.responses,
        ):
            invalid("representation", "control or a calculated representation")
        selected = (
            self.reduced.partner_atoms
            if representation == "reduced"
            else self.footprint_atoms
        )
        response = self.responses.get(representation, self.control)
        info = response.metadata.get("partner_representation", {})
        edges, weights, _ = _graph(
            self.explicit,
            self.edges,
            self.weights,
            representation,
            selected,
            self.match_interface_weight,
            increment=info.get("added_per_edge"),
            target=info.get("target_stiffness"),
            scale=info.get("interface_scale"),
        )
        return edges.copy(), weights.copy()

    def rows(self):
        """Yield edge counts, weight sums and receptor coverage for each graph."""
        receptor = self.explicit.receptor_atoms
        partner = self.explicit.partner_atoms
        for name, response in {"control": self.control, **self.responses}.items():
            edges, weights = self.contacts(name)
            internal = np.isin(edges, receptor).all(axis=1)
            within = np.isin(edges, partner).all(axis=1)
            cross = _cross(edges, receptor, partner)
            interface = _interface_atoms(edges, receptor, partner)
            background = np.isin(edges, self.explicit.background_atoms).any(axis=1)
            local = (
                np.isin(edges, self.footprint_atoms).all(axis=1)
                if name == "footprint"
                else np.zeros(len(edges), dtype=bool)
            )
            info = response.metadata.get("partner_representation", {})
            nodes = len(response.metadata["node_map"]["atom_index"])
            yield dict(
                representation=name,
                nodes=nodes,
                partner_nodes=nodes
                - len(receptor)
                - len(self.explicit.background_atoms),
                n_modes=response.n_modes,
                receptor_edges=int(internal.sum()),
                receptor_weight=float(weights[internal].sum()),
                interface_edges=int(cross.sum()),
                interface_weight=float(weights[cross].sum()),
                interface_scale=info.get("interface_scale", 1.0)
                if name in ("explicit", "reduced")
                else None,
                partner_edges=int(within.sum()),
                partner_weight=float(weights[within].sum()),
                background_edges=int(background.sum()),
                background_weight=float(weights[background].sum()),
                interface_atoms=interface.tolist(),
                coverage=len(interface) / len(receptor),
                reinforced_edges=int(local.sum()),
                reinforced_atoms=receptor[np.isin(receptor, edges[local])].tolist(),
                added_weight=info.get("added_weight", 0.0),
                effective_stiffness=self.effective_stiffness[name]
                if self.match_effective_stiffness
                else None,
            )

    def _shared(self):
        shared = self.control.source_atoms[:, None] != self.control.receiver_atoms
        shared &= np.isfinite(self.control.matrix)
        for response in self.responses.values():
            shared &= np.isfinite(response.matrix)
        return shared

    @property
    def paired_counts(self):
        """Shared finite non-self sources at each receptor receiver."""
        return self._shared().sum(axis=0)

    @property
    def delta_sensitivity(self):
        """Mean change from the control on identical pairs in all representations."""
        shared = self._shared()
        return {
            name: _prs_profiles(
                np.where(shared, response.matrix - self.control.matrix, np.nan),
                self.control.source_atoms,
                self.control.receiver_atoms,
            )[1]
            for name, response in self.responses.items()
        }

    def _check(self):
        """Audit the source graph, the shared control and each recorded intervention."""
        pair = self.explicit
        pair._check()
        nodes = atom_axis(pair.with_partner.metadata["node_map"]["atom_index"])
        check_graph(nodes, self.edges, self.weights)
        if not isinstance(self.attribution, dict):
            invalid("path", "comparison credits")
        base = self.control
        target = None
        if self.match_effective_stiffness:
            measured = self.effective_stiffness
            if (
                not isinstance(measured, dict)
                or set(measured) != {"control", *self.responses}
                or len(self.responses) < 2
                or type(measured["control"]) is not float
                or measured["control"] != 0
                or type(measured["explicit"]) is not float
                or not np.isfinite(measured["explicit"])
                or measured["explicit"] <= 0
            ):
                invalid("path", "a positive relaxed stiffness and its deletion control")
            target = measured["explicit"]
        if self.reduced is not None:
            other = self.reduced
            other._check()
            if (
                not np.array_equal(other.receptor_atoms, pair.receptor_atoms)
                or not np.isin(other.partner_atoms, pair.partner_atoms).all()
                or len(other.partner_atoms) >= len(pair.partner_atoms)
                or not np.array_equal(
                    other.without_partner.matrix, base.matrix, equal_nan=True
                )
                or not np.array_equal(other.without_partner.raw, base.raw)
                or other.without_partner.metadata
                != dict(
                    base.metadata,
                    partner_comparison=other.with_partner.metadata[
                        "partner_comparison"
                    ],
                )
            ):
                invalid(
                    "path", "one shared deletion control and a proper partner subset"
                )
        for name, response in self.responses.items():
            if name == "explicit":
                continue
            meta = response.metadata
            info = meta.get("partner_representation")
            if not isinstance(info, dict):
                invalid("path", "the representation and its weight convention")
            if name == "reduced":
                selected = self.reduced.partner_atoms
                match = info.get("match_interface_weight")
                if not isinstance(match, bool):
                    invalid("path", "the reduced interface weight convention")
                expected_nodes = nodes[
                    ~np.isin(nodes, np.setdiff1d(pair.partner_atoms, selected))
                ]
            else:
                selected = atom_axis(info.get("footprint_atoms"))
                match = False
                response._check_arrays()
                expected_nodes = base.metadata["node_map"]["atom_index"]
                if (
                    not np.isin(selected, pair.receptor_atoms).all()
                    or meta.get("response_context") != "footprint"
                    or any(
                        meta.get(key) != base.metadata[key]
                        for key in (
                            "type",
                            "source_frame",
                            "source_chemical_state_index",
                            "boundary",
                            "cutoff",
                            "spring",
                            "units",
                            "coordinate_digest_nm",
                            "partner_comparison",
                        )
                    )
                    or response.total_modes != base.total_modes
                    or response.n_modes != base.n_modes
                    or np.any(response.matrix < 0)
                    or (
                        not response.normalized
                        and not np.array_equal(response.matrix, response.raw)
                    )
                ):
                    invalid("path", "a footprint on the original unreinforced control")
            _, _, expected = _graph(
                pair,
                self.edges,
                self.weights,
                name,
                selected,
                match,
                increment=info.get("added_per_edge"),
                target=target,
                scale=info.get("interface_scale"),
            )
            if target is not None:
                if not matched(measured[name], target):
                    invalid("path", "agreement with the relaxed stiffness target")
                expected["effective_stiffness"] = measured[name]
            if (
                info != expected
                or not np.array_equal(
                    meta.get("node_map", {}).get("atom_index"), expected_nodes
                )
                or response.normalized != base.normalized
                or not np.array_equal(response.source_atoms, base.source_atoms)
                or not np.array_equal(response.receiver_atoms, base.receiver_atoms)
            ):
                invalid("path", "matched receptor axes and recorded weight changes")

    def save(self, path):
        """Save the original graph and each PRS once to a new NPZ archive."""
        self._check()
        arrays, original = self.explicit._archive_data()
        arrays.update(
            edges=self.edges,
            weights=self.weights,
            reduced_atoms=(
                self.reduced.partner_atoms
                if self.reduced is not None
                else np.empty(0, dtype=np.int64)
            ),
        )
        meta = dict(
            schema=self._schema,
            explicit=original,
            graph_digest=_graph_digest(self.edges, self.weights),
            attribution=self.attribution,
            weight_unit="dimensionless",
            reduced_attribution=self.reduced.attribution
            if self.reduced is not None
            else None,
        )
        if self.match_effective_stiffness:
            meta["effective_stiffness"] = self.effective_stiffness
        for name in ("reduced", "footprint"):
            response = self.responses.get(name)
            meta[name] = _response_info(response) if response is not None else None
            for field in ("matrix", "raw"):
                arrays[f"{name}_{field}"] = (
                    getattr(response, field) if response is not None else np.empty(0)
                )
        write_result_archive(path, meta, **arrays)

    @classmethod
    def load(cls, path):
        """Validate the archive without recomputing modes or recording new uses."""
        fields = [
            *PartnerResponse._fields,
            "edges",
            "weights",
            "reduced_atoms",
            "reduced_matrix",
            "reduced_raw",
            "footprint_matrix",
            "footprint_raw",
        ]
        arrays, meta = read_numeric_archive(path, cls._schema, fields)
        if meta.get("weight_unit") != "dimensionless":
            invalid("path", "dimensionless edge weights")
        if (
            arrays["edges"].dtype.kind not in "iu"
            or arrays["weights"].dtype.kind != "f"
            or (
                meta.get("graph_digest")
                != _graph_digest(arrays["edges"], arrays["weights"])
            )
        ):
            invalid("path", "the original prepared graph and spring weights")
        pair = PartnerResponse._from_archive(arrays, meta.get("explicit"))
        atoms = atom_axis(arrays["reduced_atoms"], allow_empty=True)
        responses = {}
        for name in ("reduced", "footprint"):
            raw, matrix = arrays[name + "_raw"], arrays[name + "_matrix"]
            if meta.get(name) is None:
                if raw.shape != (0,) or matrix.shape != (0,):
                    invalid("path", "empty fields for omitted representations")
                responses[name] = None
            else:
                responses[name] = _restore_response(
                    meta[name],
                    raw,
                    matrix,
                    pair.source_atoms,
                    pair.receiver_atoms,
                    pair.with_partner.normalized,
                )
        reduced = responses["reduced"]
        credit = meta.get("reduced_attribution")
        if reduced is not None:
            if (
                not isinstance(credit, dict)
                or "partner_comparison" not in reduced.metadata
            ):
                invalid("path", "reduced partner context and credits")
            reduced = _reduced_pair(pair, atoms, reduced, credit)
        elif len(atoms) or credit is not None:
            invalid("path", "a response for the recorded reduced partner")
        result = cls(
            pair,
            reduced,
            responses["footprint"],
            arrays["edges"],
            arrays["weights"],
            meta.get("attribution"),
            meta.get("effective_stiffness"),
        )
        result._check()
        return result


def _intervention(
    model, pair, edges, weights, name, selected, match, dense_memory_mib, target
):
    """Reuse the prepared graph with only the declared deletions or increments."""
    removed = pair.partner_atoms
    if name == "reduced":
        removed = np.setdiff1d(removed, selected)
    keep = np.flatnonzero(~np.isin(model.atom_indices, removed))
    network = model._isolated_subgraph(keep)
    kept, values, info = _graph(
        pair,
        edges,
        weights,
        name,
        selected,
        match,
        distances=model._network.distances,
        target=target.value if target is not None else None,
        scale=target.interface_scale(network, selected)
        if target is not None and name == "reduced"
        else None,
    )
    if not np.array_equal(network.atom_indices[network._network.edges], kept):
        invalid("model", "the original order of the surviving prepared edges")
    network._weights = values
    if target is not None:
        info["effective_stiffness"] = target.verify(network)
    positions = {atom: i for i, atom in enumerate(network.atom_indices)}
    response, methods = _solve_response(
        network,
        [positions[i] for i in pair.source_atoms],
        [positions[i] for i in pair.receiver_atoms],
        name,
        pair.n_modes,
        pair.with_partner.normalized,
        dense_memory_mib,
    )
    if target is not None:
        methods = [*methods, "VSA"]
    response.metadata["partner_representation"] = info
    if name == "reduced":
        response.metadata["response_context"] = "with_partner"
        response.metadata["partner_comparison"] = _comparison_axes(
            pair.receptor_atoms,
            selected,
            pair.source_atoms,
            pair.receiver_atoms,
            pair.n_modes,
            response.normalized,
        )
    else:
        methods = [*methods, "footprint"]
        response.metadata["partner_comparison"] = pair.without_partner.metadata[
            "partner_comparison"
        ].copy()
    if target is not None or name == "footprint":
        response = replace(
            response, attribution=record("perturbation_response", [*methods, "PRS"])
        )
    return response, methods


@signal(tags=["enm", "response", "partner"])
@arg_digest()
def compare_partner_representations(
    model,
    receptor,
    partner,
    *,
    reduced_partner=None,
    footprint=None,
    match_interface_weight=False,
    match_effective_stiffness=False,
    sources=None,
    receivers=None,
    n_modes="all",
    normalize=True,
    dense_memory_mib=256,
    skip_digestion=False,
):
    """Compare mobile and locally reinforced models against the same deletion.

    The full partner is always evaluated. The control removes all its nodes
    from the prepared complex. Other components stay mobile. Compare the
    resulting receptor PRS on the same finite, non-self pairs.

    Parameters
    ----------
    model : GaussianNetworkModel or AnisotropicNetworkModel
        Nonperiodic central-spring complex including the detailed partner.
    receptor, partner : str, int, list of int or numpy.ndarray
        Disjoint MolSysMT selections or original model positions.
    reduced_partner : str, int, list of int or numpy.ndarray, optional
        Keep this nonempty proper subset of the partner mobile. A selection
        expression intersects the partner. Integers index the full model.
    footprint : str, list of int or numpy.ndarray, optional
        Use "interface" for the receptor nodes in direct contact with the
        explicit partner, or specify a receptor site. A selection expression
        intersects the receptor. Integers index the full model. Distribute
        the full receptor–partner spring weight (or the matched stiffness)
        evenly over existing edges inside the site in the deletion control.
    match_interface_weight : bool, default=False
        Rescale only direct receptor–partner springs in the reduced model
        to the sum in the explicit model. Other surviving weights are fixed.
    match_effective_stiffness : bool, default=False
        Match half the trace of the receptor operator change from deletion
        after relaxing all other nodes. Multiply direct reduced interface
        springs by one positive factor up to 64, or add this stiffness
        within the footprint. Requires at least one approximation and
        excludes ``match_interface_weight=True``. The fit uses no PRS values.
    sources, receivers : str, int, list of int or numpy.ndarray, optional
        Receptor positions or selection expressions, as in
        ``compare_partner_response``.
    n_modes : int or "all", default="all"
        Positive mode count requested independently on each graph.
    normalize : bool, default=True
        Normalize each PRS row by its self-response in its own network.
    dense_memory_mib : float, default=256
        Dense workspace budget per spectral calculation. Static matching
        also requires space for six square float64 operators.
    skip_digestion : bool, default=False
        Reserved for validated internal calls.

    Returns
    -------
    PartnerRepresentationComparison
        Responses, original atom pairs, dimensionless weights, common
        coverage, signed changes and references for the selected methods.

    Raises
    ------
    elastnetmt.ArgumentError
        Invalid selection, mode window, weight match or footprint.
    elastnetmt.DegenerateNetworkError
        A requested graph contains unconstrained motions.
    elastnetmt.InvalidSpectrumError
        A requested spectrum cannot be certified.

    Examples
    --------
    With the peptide heavy atoms included in a prepared complex, compare
    the full peptide, its Cα nodes and a local contact reinforcement.

    .. code-block:: python

        comparison = enm.compare_partner_representations(
            model, receptor='chain_id=="A"', partner='chain_id=="B"',
            reduced_partner='atom_name=="CA"', footprint="interface",
            match_interface_weight=True,
        )
        print(list(comparison.rows()))
    """
    if match_interface_weight and reduced_partner is None:
        invalid("match_interface_weight", "a reduced partner to rescale")
    if match_effective_stiffness and (
        match_interface_weight or (reduced_partner is None and footprint is None)
    ):
        invalid(
            "match_effective_stiffness",
            "a reduced partner or footprint without a nominal match",
        )
    software = f"molsysmt:{msm.__version__}"
    reduced = local = None
    target = measured = None
    with _without_tracking():
        explicit, citations = _mobile_response(
            model,
            receptor,
            partner,
            sources,
            receivers,
            n_modes,
            normalize,
            dense_memory_mib,
        )
        control_methods = citations["without_partner"]
        methods = [*control_methods, *citations["with_partner"]]
        edges = model.atom_indices[model._network.edges]
        weights = model._weights.copy()
        if match_effective_stiffness:
            target = StiffnessTarget.from_complex(model, explicit, dense_memory_mib)
            measured = {"control": 0.0, "explicit": target.value}
        if reduced_partner is not None:
            selected = _subset_atoms(
                model, reduced_partner, explicit.partner_atoms, "reduced_partner"
            )
            if len(selected) == len(explicit.partner_atoms):
                invalid("reduced_partner", "a proper subset of the detailed partner")
            response, used = _intervention(
                model,
                explicit,
                edges,
                weights,
                "reduced",
                selected,
                match_interface_weight,
                dense_memory_mib,
                target,
            )
            if target is not None:
                measured["reduced"] = response.metadata["partner_representation"][
                    "effective_stiffness"
                ]
            reduced = _reduced_pair(
                explicit,
                selected,
                response,
                record(
                    "compare_partner_response",
                    [*control_methods, *used, "PRS", software],
                ),
            )
            methods.extend(used)
        if footprint is not None:
            site = (
                _interface_atoms(edges, explicit.receptor_atoms, explicit.partner_atoms)
                if isinstance(footprint, str) and footprint == "interface"
                else _subset_atoms(
                    model, footprint, explicit.receptor_atoms, "footprint"
                )
            )
            local, used = _intervention(
                model,
                explicit,
                edges,
                weights,
                "footprint",
                site,
                False,
                dense_memory_mib,
                target,
            )
            if target is not None:
                measured["footprint"] = local.metadata["partner_representation"][
                    "effective_stiffness"
                ]
            methods.extend(used)
    return PartnerRepresentationComparison(
        explicit,
        reduced,
        local,
        edges,
        weights,
        record("compare_partner_representations", [*methods, "PRS", software]),
        measured,
    )
