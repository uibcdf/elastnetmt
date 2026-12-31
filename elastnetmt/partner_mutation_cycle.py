"""Double substitution cycles of partner effects on receptor pair fluctuations."""

from collections.abc import Mapping
from dataclasses import dataclass, replace

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import read_numeric_archive
from ._private.arguments import invalid
from ._private.network_analysis import write_result_archive
from .contact_changes import _pair, _weights_by_pair
from .partner_fluctuations import (
    _CONTEXTS,
    PartnerFluctuationComparison,
    _partner_panel,
)

_VARIANTS = ("single_a", "single_b", "double")
_STATES = ("reference", *_VARIANTS)
# Common reference data belong to a single graph per context. The reference
# keys of a partial atom map can differ, so each map is stored in full.
_SHARED = {
    "reference_receptor_atoms",
    "reference_partner_atoms",
    *(
        f"{context}_reference_{key}"
        for context in _CONTEXTS
        for key in ("atoms", "edges", "weights", "relative_fluctuations")
    ),
}


def _cycle(values):
    """Change in the effect of substitution B when A is present."""
    return (values["double"] - values["single_a"]) - (
        values["single_b"] - values["reference"]
    )


def _check_credits(credits):
    if (
        not isinstance(credits, dict)
        or credits.get("operation") != "compare_partner_mutation_cycle"
    ):
        invalid("path", "the comparison credits for a partner mutation cycle")


@dataclass(frozen=True)
class PartnerMutationCycle:
    """Eight native networks on one reference reporter axis.

    The fields ``single_a``, ``single_b`` and ``double`` compare each
    preparation directly with the same reference. Each is a
    :class:`~elastnetmt.PartnerFluctuationComparison` with both contact
    tables, atom identities and settings. In ANM the fit uses the same
    receptor sites across the entire panel. All matrices use inverse
    model spring units. A missing term leaves the cycle unavailable.
    """

    single_a: PartnerFluctuationComparison
    single_b: PartnerFluctuationComparison
    double: PartnerFluctuationComparison
    attribution: dict

    _schema = "elastnetmt.partner_mutation_cycle@1"
    _fields = (
        *sorted(_SHARED),
        *(
            name + "_" + key
            for name in _VARIANTS
            for key in PartnerFluctuationComparison._fields
            if key not in _SHARED
        ),
    )

    @property
    def reference_atoms(self):
        """Original reference atom indices in reporter order."""
        return self.single_a.reference_atoms

    @property
    def atom_maps(self):
        """Full reference-to-variant atom correspondences by variant label."""
        return {key: getattr(self, key).atom_map for key in _VARIANTS}

    @property
    def alignment_atoms(self):
        """Original reference atoms defining the shared ANM fit, or None in GNM."""
        atoms = self.single_a.with_partner.reference_metadata.get("alignment_atoms")
        return None if atoms is None else np.asarray(atoms, dtype=np.int64)

    def _matrices(self, context):
        ref = getattr(self.single_a, context).reference_relative_fluctuations
        return {
            "reference": ref,
            **{
                name: getattr(
                    getattr(self, name), context
                ).variant_relative_fluctuations
                for name in _VARIANTS
            },
        }

    @property
    def without_partner(self):
        """Pair fluctuations in each of the four partner-deleted graphs (B)."""
        return self._matrices("without_partner")

    @property
    def with_partner(self):
        """Pair fluctuations in each of the four intact graphs (C)."""
        return self._matrices("with_partner")

    @property
    def effects(self):
        """Partner effect C minus B for reference, single_a, single_b and double."""
        b, c = self.without_partner, self.with_partner
        return {name: c[name] - b[name] for name in _STATES}

    @property
    def without_partner_cycle(self):
        """Double minus both singles plus reference in B."""
        return _cycle(self.without_partner)

    @property
    def with_partner_cycle(self):
        """Double minus both singles plus reference in C."""
        return _cycle(self.with_partner)

    @property
    def effect_cycle(self):
        """Double minus both singles plus reference for the partner effect."""
        return _cycle(self.effects)

    def _present(self):
        return np.logical_and.reduce(
            [getattr(self, name).variant_atoms >= 0 for name in _VARIANTS]
        )

    @property
    def paired_counts(self):
        """Number of other sites measured in all eight graphs for each reporter."""
        present = self._present()
        return present.astype(np.int64) * (present.sum() - 1)

    def rows(self):
        """Yield one record per distinct pair with None for missing terms or cycles."""
        streams = [getattr(self, name).rows() for name in _VARIANTS]
        for first, second, double in zip(*streams, strict=True):
            variants = dict(zip(_VARIANTS, (first, second, double), strict=True))

            def collect(field):
                return {
                    "reference": first["reference_" + field],
                    **{key: row["variant_" + field] for key, row in variants.items()},
                }

            pairs = collect("pair")
            b, c, effects = (
                collect("without_partner"),
                collect("with_partner"),
                collect("effect"),
            )
            complete = None not in pairs.values()
            yield dict(
                pairs=pairs,
                without_partner=b,
                with_partner=c,
                effects=effects,
                without_partner_cycle=_cycle(b) if complete else None,
                with_partner_cycle=_cycle(c) if complete else None,
                effect_cycle=_cycle(effects) if complete else None,
            )

    def spring_rows(self):
        """Yield the four native spring weights and their signed cycle per edge.

        Include the union of contacts expressible on the reference atom
        axis, independently of the reporter selection. A missing edge on
        mapped atoms has zero weight. A missing endpoint makes the weight
        and cycle unavailable. Contacts with no reference pair remain in
        each variant's underlying contact table. The flag ``retained``
        marks pairs that survive partner deletion with the same weights.
        These are raw spring weights before any mechanical relaxation.
        ``additive_weight`` is the sum of the singles minus the reference.
        A negative prediction is exposed without clipping it to zero.
        """
        original = self.single_a.with_partner
        reference = _weights_by_pair(
            original.reference_edges, original.reference_weights
        )
        contacts = set(reference)
        maps = self.atom_maps
        native = {}
        for name, mapping in maps.items():
            graph = getattr(self, name).with_partner
            native[name] = _weights_by_pair(graph.variant_edges, graph.variant_weights)
            inverse = {other: atom for atom, other in mapping.items()}
            contacts.update(
                _pair(inverse[i], inverse[j])
                for i, j in native[name]
                if i in inverse and j in inverse
            )
        partner = set(self.single_a.reference_partner_atoms)
        for i, j in sorted(contacts):
            pairs = {"reference": (i, j)}
            weights = {"reference": reference.get((i, j), 0.0)}
            for name, mapping in maps.items():
                if i in mapping and j in mapping:
                    pair = _pair(mapping[i], mapping[j])
                    pairs[name] = pair
                    weights[name] = native[name].get(pair, 0.0)
                else:
                    pairs[name] = weights[name] = None
            yield dict(
                pairs=pairs,
                weights=weights,
                additive_weight=(
                    weights["single_a"] + weights["single_b"] - weights["reference"]
                    if weights["single_a"] is not None
                    and weights["single_b"] is not None
                    else None
                ),
                retained=i not in partner and j not in partner,
                weight_cycle=_cycle(weights) if None not in weights.values() else None,
            )

    def _check(self):
        """Require the same two reference graphs and fit in every comparison."""
        ref = self.single_a
        common = set(ref.reference_receptor_atoms)
        for name in _VARIANTS:
            pair = getattr(self, name)
            common.intersection_update(pair.atom_map)
            for context in _CONTEXTS:
                first, other = getattr(ref, context), getattr(pair, context)
                if (
                    first.n_modes != other.n_modes
                    or first.reference_metadata != other.reference_metadata
                    or not np.array_equal(first.reference_atoms, other.reference_atoms)
                    or not np.array_equal(first.reference_edges, other.reference_edges)
                    or not np.array_equal(
                        first.reference_weights, other.reference_weights
                    )
                    or not np.array_equal(
                        first.reference_relative_fluctuations,
                        other.reference_relative_fluctuations,
                    )
                ):
                    invalid(
                        "path",
                        "the same reference graphs, measurements and mode window",
                    )
            if not np.array_equal(
                ref.reference_receptor_atoms, pair.reference_receptor_atoms
            ) or not np.array_equal(
                ref.reference_partner_atoms, pair.reference_partner_atoms
            ):
                invalid("path", "one reference receptor and one reference partner")
        if self._present().sum() < 2:
            invalid(
                "path", "two or more reporter atoms shared by all four preparations"
            )
        if ref.with_partner.reference_metadata["type"] == "AnisotropicNetworkModel":
            anchors = [i for i in ref.reference_receptor_atoms if i in common]
            if len(anchors) < 3 or not np.array_equal(self.alignment_atoms, anchors):
                invalid("path", "the ANM fit on all and only shared receptor atoms")

    def save(self, path):
        """Save all eight graphs, maps, measurements and credits to a new NPZ."""
        arrays, meta = self._archive_data()
        write_result_archive(path, meta, **arrays)

    def _archive_data(self):
        _check_credits(self.attribution)
        self._check()
        arrays = {}
        meta = dict(schema=self._schema, attribution=self.attribution)
        for name in _VARIANTS:
            fields, meta[name] = getattr(self, name)._archive_data()
            for key, value in fields.items():
                if key in _SHARED:
                    arrays.setdefault(key, value)
                else:
                    arrays[name + "_" + key] = value
        return arrays, meta

    @classmethod
    def load(cls, path):
        """Validate a cycle archive without executing models or recording new uses."""
        arrays, meta = read_numeric_archive(path, cls._schema, cls._fields)
        return cls._from_archive(arrays, meta)

    @classmethod
    def _from_archive(cls, arrays, meta):
        if not isinstance(meta, dict) or meta.get("schema") != cls._schema:
            invalid("path", "a partner mutation cycle")
        fields = PartnerFluctuationComparison._fields
        _check_credits(meta.get("attribution"))
        results = {}
        for name in _VARIANTS:
            data = {
                key: arrays[key if key in _SHARED else name + "_" + key]
                for key in fields
            }
            results[name] = PartnerFluctuationComparison._from_archive(
                data, meta.get(name)
            )
        result = cls(**results, attribution=meta["attribution"])
        result._check()
        return result


def _selectors(value, name):
    if isinstance(value, Mapping):
        if set(value) != set(_STATES):
            invalid(
                name, "a selector for each of reference, single_a, single_b and double"
            )
        return value
    return dict.fromkeys(_STATES, value)


@signal(tags=["enm", "contacts", "partner", "mutation"])
@arg_digest()
def compare_partner_mutation_cycle(
    reference,
    single_a,
    single_b,
    double,
    receptor,
    partner,
    *,
    atom_maps=None,
    nodes=None,
    n_modes="all",
    dense_memory_mib=256,
    skip_digestion=False,
):
    """Measure nonadditivity of two substitutions in a partner effect.

    Each complex C supplies its control B by removing only the selected
    partner and its incident springs. For each receptor pair, calculate
    the double minus both singles plus the reference separately for B,
    C and the effect C minus B. This is a mechanical fluctuation contrast.
    Binding free energies require a separate measurement.

    Parameters
    ----------
    reference, single_a, single_b, double : GaussianNetworkModel or AnisotropicNetworkModel
        Four prepared nonperiodic complexes with the same family, cutoff
        and spring settings. Supply the original, each single substitution
        and both together. The caller verifies the chemical identities.
    receptor, partner : str, int, list of int, numpy.ndarray or dict
        Disjoint MolSysMT selections or full model positions. Use one
        selector for all models or a dictionary of selectors with keys
        reference, single_a, single_b and double. Other nodes stay mobile.
    atom_maps : dict, optional
        Keys single_a, single_b and double. Each value maps original
        reference atom indices to original atom indices in that variant
        across the entire complex. Partial one-to-one maps are supported.
        None asserts identical atom indexing for that variant. Omit the
        argument only when all four systems share atom indexing.
    nodes : str, list of int or numpy.ndarray, optional
        Reference model positions in the receptor or a selection intersected
        with it. Default is the whole receptor. At least two reporters must
        map to all variants. ANM removes rigid motion on all shared receptor
        sites, requiring three noncollinear sites in every preparation.
    n_modes : int or "all", default="all"
        Positive modes requested independently on each of the eight graphs.
    dense_memory_mib : float, default=256
        Dense solver budget per graph. Stored matrices also require space
        quadratic in the number of reporters.
    skip_digestion : bool, default=False
        Reserved for internal use.

    Returns
    -------
    PartnerMutationCycle
        Original measurements, signed cycles and contact comparisons in
        the reference reporter order. Missing comparisons are NaN in
        matrices and None in pair records.

    Raises
    ------
    elastnetmt.ArgumentError
        Incompatible models, selectors, correspondence or projection.
    elastnetmt.DegenerateNetworkError
        Extra unconstrained motions in a native or partner-deleted network.
    elastnetmt.InvalidSpectrumError
        The requested spectrum cannot be certified.

    Examples
    --------
    Compare a mobile peptide across four mapped enzyme preparations.

    .. code-block:: python

        result = enm.compare_partner_mutation_cycle(
            wt, variant_a, variant_b, variant_ab,
            receptor='chain_id=="A"', partner='chain_id=="B"',
            atom_maps=maps, nodes=[0, 18],
        )
        print(next(result.rows()))
    """
    receptors = _selectors(receptor, "receptor")
    partners = _selectors(partner, "partner")
    if atom_maps is None:
        atom_maps = dict.fromkeys(_VARIANTS)
    if not isinstance(atom_maps, Mapping) or set(atom_maps) != set(_VARIANTS):
        invalid(
            "atom_maps", "one correspondence for each of single_a, single_b and double"
        )
    variants = {
        name: (model, receptors[name], partners[name], atom_maps[name])
        for name, model in zip(_VARIANTS, (single_a, single_b, double), strict=True)
    }
    with _without_tracking():
        results, methods = _partner_panel(
            reference,
            receptors["reference"],
            partners["reference"],
            variants,
            nodes,
            n_modes,
            dense_memory_mib,
        )
    result = PartnerMutationCycle(**results, attribution={})
    result._check()
    return replace(
        result, attribution=record("compare_partner_mutation_cycle", methods)
    )
