"""Compare a partner's mechanical effect across mapped receptors."""

from copy import deepcopy
from dataclasses import dataclass
from os import PathLike

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import invalid
from ._private.contact_graph import atom_correspondence
from ._private.network_analysis import _prs_profiles, write_result_archive
from .partners import PartnerResponse

_ROLES = ("reference", "variant")


def _read_pair(value):
    if isinstance(value, (str, PathLike)):
        return PartnerResponse.load(value)
    value._check()
    return deepcopy(value)


def _spring_settings(spring):
    """Compare the law and its scales, excluding system-specific assignments."""
    if not isinstance(spring, dict) or not isinstance(spring.get("kind"), str):
        invalid("variant", "recorded spring parameters")
    assignments = {
        "atomic_contacts": ("contributing_atom_indices", "contact_provider"),
        "atomic_distance": ("contributing_atom_indices", "atomistic_atom_indices"),
        "secondary_structure": ("group_indices", "dssp_codes"),
        "footprint": ("atom_indices",),
    }
    local = assignments.get(spring["kind"], ())
    return {
        k: v for k, v in spring.items() if k != "source_topology" and k not in local
    }


def _check_settings(reference, variant):
    first = reference.with_partner
    second = variant.with_partner
    if reference.n_modes != variant.n_modes:
        invalid("variant", "the same requested positive-mode window")
    if first.normalized != second.normalized:
        invalid("variant", "the same PRS normalization")
    _check_law(first.metadata, second.metadata)


def _check_law(first, second, *, argument="variant"):
    """Check matching model settings while allowing topology-specific assignments."""
    for key in ("type", "cutoff"):
        if first[key] != second[key]:
            invalid(argument, f"the same model {key} as the reference")
    if _spring_settings(first["spring"]) != _spring_settings(second["spring"]):
        invalid(argument, "the same spring law and parameters as the reference")


def _correspondence(reference, variant, atom_map):
    return atom_correspondence(
        reference.receptor_atoms, variant.receptor_atoms, atom_map
    )


def _match_axis(reference, variant, mapping):
    """Resolve one role independently. Missing positions never index an array."""
    positions = {atom: i for i, atom in enumerate(variant.tolist())}
    return np.array(
        [positions.get(mapping.get(atom), -1) for atom in reference], dtype=np.int64
    )


def _aligned_atoms(reference, variant, mapping):
    indices = _match_axis(reference, variant, mapping)
    present = indices >= 0
    indices[present] = variant[indices[present]]
    return indices


@dataclass(frozen=True)
class PartnerEffectComparison:
    """Change in a partner effect between two mapped receptor systems.

    The two original partner responses contain all four PRS matrices,
    model settings and input credits. The atom map runs from reference
    to variant. Rows and columns retain the reference order, including
    sites with no mapped observations.
    """

    reference: PartnerResponse
    variant: PartnerResponse
    atom_map: dict
    attribution: dict

    _schema = "elastnetmt.partner_effect_comparison@1"

    @property
    def source_atoms(self):
        """Original reference atom indices in row order."""
        return self.reference.source_atoms

    @property
    def receiver_atoms(self):
        """Original reference atom indices in column order."""
        return self.reference.receiver_atoms

    @property
    def variant_source_atoms(self):
        """Variant source atom per reference row, or -1 if unavailable."""
        return _aligned_atoms(
            self.source_atoms, self.variant.source_atoms, self.atom_map
        )

    @property
    def variant_receiver_atoms(self):
        """Variant receiver atom per reference column, or -1 if unavailable."""
        return _aligned_atoms(
            self.receiver_atoms, self.variant.receiver_atoms, self.atom_map
        )

    def _paired_effects(self):
        rows = _match_axis(self.source_atoms, self.variant.source_atoms, self.atom_map)
        cols = _match_axis(
            self.receiver_atoms, self.variant.receiver_atoms, self.atom_map
        )
        ref = self.reference.delta
        var = np.full(ref.shape, np.nan)
        present = np.ix_(rows >= 0, cols >= 0)
        selected = np.ix_(rows[rows >= 0], cols[cols >= 0])
        var[present] = (
            self.variant.with_partner.matrix[selected]
            - self.variant.without_partner.matrix[selected]
        )
        shared = self.source_atoms[:, None] != self.receiver_atoms
        shared &= np.isfinite(ref) & np.isfinite(var)
        ref[~shared] = np.nan
        var[~shared] = np.nan
        return ref, var

    @property
    def delta(self):
        """Variant minus reference partner effect, NaN for excluded pairs."""
        ref, var = self._paired_effects()
        return var - ref

    @property
    def paired_counts(self):
        """Number of finite non-self pairs shared by all four conditions."""
        return np.isfinite(self.delta).sum(axis=0)

    @property
    def delta_sensitivity(self):
        """Mean change by receiver on common support, NaN without support."""
        return _prs_profiles(self.delta, self.source_atoms, self.receiver_atoms)[1]

    def rows(self):
        """Yield receiver records with the two effects on the same paired sources."""
        ref, var = self._paired_effects()
        delta = var - ref
        counts = np.isfinite(delta).sum(axis=0)
        means = [
            _prs_profiles(m, self.source_atoms, self.receiver_atoms)[1]
            for m in (ref, var, delta)
        ]
        for i, atom in enumerate(self.variant_receiver_atoms):
            yield {
                "reference_atom": int(self.receiver_atoms[i]),
                "variant_atom": int(atom) if atom >= 0 else None,
                "paired_count": int(counts[i]),
                "reference_effect": float(means[0][i]) if counts[i] else None,
                "variant_effect": float(means[1][i]) if counts[i] else None,
                "delta_sensitivity": float(means[2][i]) if counts[i] else None,
            }

    def save(self, path):
        """Save both original partner results, their map and comparison credits."""
        if not isinstance(self.attribution, dict):
            invalid("path", "comparison credits")
        mapping = _correspondence(self.reference, self.variant, self.atom_map)
        meta = dict(schema=self._schema, attribution=self.attribution)
        arrays = dict(
            reference_map=np.asarray(list(mapping)),
            variant_map=np.asarray(list(mapping.values())),
        )
        for role in _ROLES:
            fields, meta[role] = getattr(self, role)._archive_data()
            arrays.update({f"{role}_{key}": value for key, value in fields.items()})
        _check_settings(self.reference, self.variant)
        write_result_archive(path, meta, **arrays)

    @classmethod
    def load(cls, path):
        """Restore a comparison without solving a network or registering new uses."""
        fields = ["reference_map", "variant_map"]
        fields.extend(
            f"{role}_{key}" for role in _ROLES for key in PartnerResponse._fields
        )
        arrays, meta = read_numeric_archive(path, cls._schema, fields)
        source = atom_axis(arrays["reference_map"])
        target = atom_axis(arrays["variant_map"])
        if source.shape != target.shape or not isinstance(
            meta.get("attribution"), dict
        ):
            invalid("path", "paired receptor atom maps and comparison credits")
        results = {}
        for role in _ROLES:
            data = {key: arrays[f"{role}_{key}"] for key in PartnerResponse._fields}
            results[role] = PartnerResponse._from_archive(data, meta.get(role))
        mapping = dict(zip(source.tolist(), target.tolist(), strict=True))
        _check_settings(**results)
        _correspondence(**results, atom_map=mapping)
        return cls(**results, atom_map=mapping, attribution=meta["attribution"])


@signal(tags=["enm", "response", "partner"])
@arg_digest()
def compare_partner_effects(reference, variant, *, atom_map=None, skip_digestion=False):
    """Compare how one partner changes two receptors' perturbation responses.

    Compute the with-minus-without change in each receptor. Subtract the
    reference change from the variant change for each matched pair before
    averaging by receiver. Include only non-self pairs with observations
    in all four conditions.

    Parameters
    ----------
    reference, variant : PartnerResponse or str
        Results of ``compare_partner_response`` or paths to their NPZ archives.
        Both must use the same model family, cutoff, spring settings,
        normalization, units and requested mode window.
    atom_map : dict, optional
        Original reference receptor atom indices mapped one-to-one to
        variant receptor atom indices. Omit unmatched atoms from the map.
        Omitting the whole argument asserts shared indexing and requires
        identical receptor atom sets. Source and receiver membership are
        checked separately.
    skip_digestion : bool, default=False
        Reserved for internal calls with validated arguments.

    Returns
    -------
    PartnerEffectComparison
        Signed mechanical changes on the reference axes, paired counts,
        both original responses and their recorded method credits.

    Raises
    ------
    elastnetmt.ArgumentError
        The results, correspondence or model settings are incompatible.

    Notes
    -----
    The caller establishes correspondence of the partners and experimental
    preparations. A nonzero mechanical contrast alone cannot establish a
    change in binding affinity.

    Examples
    --------
    Compare two archived results with three matched receptor atoms.

    .. code-block:: python

        result = enm.compare_partner_effects(
            "reference.npz", "variant.npz", atom_map={2: 7, 6: 10, 9: 15}
        )
        print(result.receiver_atoms, result.delta_sensitivity, result.paired_counts)
    """
    reference = _read_pair(reference)
    variant = _read_pair(variant)
    _check_settings(reference, variant)
    mapping = _correspondence(reference, variant, atom_map)
    return PartnerEffectComparison(
        reference, variant, mapping, record("compare_partner_effects", ["PRS"])
    )
