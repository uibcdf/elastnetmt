"""Four-condition comparison of partner effects on pair fluctuations."""

from dataclasses import dataclass, replace

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import atom_axis, read_numeric_archive
from ._private.arguments import invalid
from ._private.contact_graph import atom_correspondence
from ._private.network_analysis import coordinate_digest, write_result_archive
from ._private.smonitor import (
    ArgumentError,
    DegenerateNetworkError,
    InvalidSpectrumError,
)
from .contact_changes import ContactChangeComparison, _compare, _measure
from .partner_effects import _check_law
from .partners import _partner_axes

_CONTEXTS = ("without_partner", "with_partner")
_ROLES = ("reference", "variant")


def _check_attribution(attribution):
    if (
        not isinstance(attribution, dict)
        or attribution.get("operation") != "compare_partner_fluctuations"
    ):
        invalid("path", "the four-condition comparison credits")


def _role_map(mapping, receptor, partner, other_receptor, other_partner):
    """Match only like components, leaving omitted atoms unassigned."""
    r, p = set(receptor), set(partner)
    other_r, other_p = set(other_receptor), set(other_partner)
    if any(
        (i in r) != (j in other_r) or (i in p) != (j in other_p)
        for i, j in mapping.items()
    ):
        invalid(
            "atom_map",
            "correspondence within receptor, partner and background separately",
        )
    return {i: j for i, j in mapping.items() if i not in p}


def _check_deletion(full, control, role, receptor, partner):
    """The deletion must be the same prepared graph minus the nominated nodes."""
    c = getattr(full, role + "_metadata")
    b = getattr(control, role + "_metadata")
    atoms = atom_axis(c["node_map"]["atom_index"])
    if (
        not np.isin(receptor, atoms).all()
        or not np.isin(partner, atoms).all()
        or np.isin(receptor, partner).any()
    ):
        invalid("path", "disjoint receptor and partner atoms on the original graph")
    kept = ~np.isin(atoms, partner)
    edges = getattr(full, role + "_edges")
    retained = ~np.isin(edges, partner).any(axis=1)
    if (
        not np.array_equal(b["node_map"]["atom_index"], atoms[kept])
        or not np.array_equal(getattr(control, role + "_edges"), edges[retained])
        or not np.array_equal(
            getattr(control, role + "_weights"),
            getattr(full, role + "_weights")[retained],
        )
        or b["coordinate_digest_nm"] != c.get("retained_coordinate_digest_nm")
        or any(
            b[key] != c[key]
            for key in (
                "type",
                "cutoff",
                "spring",
                "source_frame",
                "source_chemical_state_index",
            )
        )
        or b.get("alignment_atoms") != c.get("alignment_atoms")
        or b.get("alignment_scope") != c.get("alignment_scope")
    ):
        invalid(
            "path", "a deletion preserving the retained nodes, geometry and springs"
        )


@dataclass(frozen=True)
class PartnerFluctuationComparison:
    """Pair fluctuations with and without a mobile partner in two preparations.

    ``without_partner`` and ``with_partner`` are native contact comparisons.
    Their relative fluctuation matrices use the same reference reporter
    order. Component arrays contain original atom indices in each system.
    """

    without_partner: ContactChangeComparison
    with_partner: ContactChangeComparison
    reference_receptor_atoms: np.ndarray
    reference_partner_atoms: np.ndarray
    variant_receptor_atoms: np.ndarray
    variant_partner_atoms: np.ndarray
    attribution: dict

    _schema = "elastnetmt.partner_fluctuations@1"
    _axes = (
        "reference_receptor_atoms",
        "reference_partner_atoms",
        "variant_receptor_atoms",
        "variant_partner_atoms",
    )
    _fields = _axes + tuple(
        context + "_" + key
        for context in _CONTEXTS
        for key in ContactChangeComparison._fields
    )

    @property
    def atom_map(self):
        """Original reference to variant atom indices for the full complex."""
        return self.with_partner.atom_map

    @property
    def reference_atoms(self):
        """Reference receptor atom indices in the measured pair order."""
        return self.with_partner.reference_atoms

    @property
    def variant_atoms(self):
        """Mapped variant receptor atoms, with -1 for missing correspondence."""
        return self.with_partner.variant_atoms

    @property
    def reference_effect(self):
        """Reference with-minus-without change in relative fluctuations."""
        return (
            self.with_partner.reference_relative_fluctuations
            - self.without_partner.reference_relative_fluctuations
        )

    @property
    def variant_effect(self):
        """Variant with-minus-without change on the same reporter axis."""
        return (
            self.with_partner.variant_relative_fluctuations
            - self.without_partner.variant_relative_fluctuations
        )

    @property
    def delta(self):
        """Variant minus reference partner effect, NaN for unavailable pairs."""
        return self.variant_effect - self.reference_effect

    @property
    def paired_counts(self):
        """Number of other reporters available in all four graphs at each site."""
        present = self.variant_atoms >= 0
        return present.astype(np.int64) * (present.sum() - 1)

    def rows(self):
        """Yield each distinct reporter pair once with all four measurements."""
        ref, var = self.reference_atoms, self.variant_atoms
        b, c = self.without_partner, self.with_partner
        for i in range(len(ref)):
            for j in range(i + 1, len(ref)):
                matched = var[i] >= 0 and var[j] >= 0
                rb = float(b.reference_relative_fluctuations[i, j])
                rc = float(c.reference_relative_fluctuations[i, j])
                vb = float(b.variant_relative_fluctuations[i, j]) if matched else None
                vc = float(c.variant_relative_fluctuations[i, j]) if matched else None
                yield dict(
                    reference_pair=(int(ref[i]), int(ref[j])),
                    variant_pair=(int(var[i]), int(var[j])) if matched else None,
                    reference_without_partner=rb,
                    reference_with_partner=rc,
                    variant_without_partner=vb,
                    variant_with_partner=vc,
                    reference_effect=rc - rb,
                    variant_effect=vc - vb if matched else None,
                    delta=(vc - vb) - (rc - rb) if matched else None,
                )

    def _check(self):
        """Audit the relationship between two internally valid contact comparisons."""
        b, c = self.without_partner, self.with_partner
        _check_law(c.reference_metadata, c.variant_metadata)
        axes = [atom_axis(getattr(self, name)) for name in self._axes]
        control_map = _role_map(self.atom_map, *axes)
        if (
            b.atom_map != control_map
            or b.n_modes != c.n_modes
            or not np.array_equal(b.reference_atoms, c.reference_atoms)
            or not np.isin(c.reference_atoms, self.reference_receptor_atoms).all()
            or any(
                condition.attribution.get("operation") != "compare_contact_changes"
                for condition in (b, c)
            )
        ):
            invalid("path", "four native graphs on the same mapped receptor reporters")
        alignment = None
        if c.reference_metadata["type"] == "AnisotropicNetworkModel":
            alignment = [
                int(i) for i in self.reference_receptor_atoms if i in control_map
            ]
            if c.reference_metadata.get("alignment_scope") == "shared_panel":
                # One panel can contain sites matched in this comparison but
                # absent elsewhere. They remain reporters, outside the fit.
                shared = set(atom_axis(c.reference_metadata.get("alignment_atoms")))
                alignment = [i for i in alignment if i in shared]
        if c.reference_metadata.get("alignment_atoms") != alignment:
            invalid("path", "the common receptor rigid-motion reference")
        for role in _ROLES:
            _check_deletion(
                c,
                b,
                role,
                getattr(self, role + "_receptor_atoms"),
                getattr(self, role + "_partner_atoms"),
            )

    def save(self, path):
        """Write both contact comparisons and their component identities to a new NPZ."""
        arrays, meta = self._archive_data()
        write_result_archive(path, meta, **arrays)

    def _archive_data(self):
        _check_attribution(self.attribution)
        arrays = {name: getattr(self, name) for name in self._axes}
        meta = dict(schema=self._schema, attribution=self.attribution)
        for condition in _CONTEXTS:
            fields, meta[condition] = getattr(self, condition)._archive_data()
            arrays.update({condition + "_" + k: v for k, v in fields.items()})
        self._check()
        return arrays, meta

    @classmethod
    def load(cls, path):
        """Restore the four native graphs without solving or recording new uses."""
        arrays, meta = read_numeric_archive(path, cls._schema, cls._fields)
        return cls._from_archive(arrays, meta)

    @classmethod
    def _from_archive(cls, arrays, meta):
        if not isinstance(meta, dict) or meta.get("schema") != cls._schema:
            invalid("path", "a partner fluctuation comparison")
        _check_attribution(meta.get("attribution"))
        results = {}
        for context in _CONTEXTS:
            fields = {
                k: arrays[context + "_" + k] for k in ContactChangeComparison._fields
            }
            results[context] = ContactChangeComparison._from_archive(
                fields, meta.get(context)
            )
        result = cls(
            **results,
            **{name: atom_axis(arrays[name]) for name in cls._axes},
            attribution=meta["attribution"],
        )
        result._check()
        return result


@signal(tags=["enm", "contacts", "partner"])
@arg_digest()
def compare_partner_fluctuations(
    reference,
    variant,
    receptor,
    partner,
    *,
    variant_receptor=None,
    variant_partner=None,
    atom_map=None,
    nodes=None,
    n_modes="all",
    dense_memory_mib=256,
    skip_digestion=False,
):
    """Compare the effect of a mobile partner on receptor pair fluctuations.

    Evaluate each complex with the partner (C) and after deleting just its
    nodes and incident springs (B). For each pair subtract the reference
    C minus B change from the variant C minus B change. Other components
    remain mobile. ANM calculations remove the infinitesimal rigid motion
    fitted on all mapped receptor nodes, independently of reporter choice.

    Parameters
    ----------
    reference, variant : GaussianNetworkModel or AnisotropicNetworkModel
        Two prepared nonperiodic complexes of the same model family,
        cutoff and spring settings. Use corresponding preparations.
    receptor, partner : str, int, list of int or numpy.ndarray
        Disjoint MolSysMT selections or full model positions. By default
        the same selectors are evaluated independently on both models.
    variant_receptor, variant_partner : str, int, list of int or numpy.ndarray, optional
        Override either selector on the variant model.
    atom_map : dict, optional
        One-to-one original reference to variant atom indices across the
        full complexes. A partial map leaves unmatched contacts unassigned.
        Omission asserts identical indexing and requires equal atom sets.
        Matches must preserve receptor, partner and background membership.
    nodes : str, list of int or numpy.ndarray, optional
        Report these reference model positions within the receptor or the
        intersection of a selection expression with the receptor. Defaults
        to all receptor nodes. At least two reporters must map. ANM needs
        at least three noncollinear mapped receptor nodes in each structure.
    n_modes : int or "all", default="all"
        Positive mode count requested independently on each graph.
    dense_memory_mib : float, default=256
        Budget for each dense spectral calculation. The four result matrices
        require additional space quadratic in the number of reporters.
    skip_digestion : bool, default=False
        Reserved for internal use.

    Returns
    -------
    PartnerFluctuationComparison
        Native contact comparisons with and without the partner and signed
        differences of mean-square relative displacement in inverse model
        spring units. Unavailable variant pairs have NaN in the matrices
        and None in the corresponding rows.

    Raises
    ------
    elastnetmt.ArgumentError
        Incompatible settings, correspondence, projection or mode request.
    elastnetmt.DegenerateNetworkError
        An original or partner-deleted network has extra unconstrained motions.
    elastnetmt.InvalidSpectrumError
        A requested spectrum cannot be certified.

    Examples
    --------
    Compare the same two receptor positions on two mapped complexes.

    .. code-block:: python

        result = enm.compare_partner_fluctuations(
            original, modified, receptor='chain_id=="A"', partner='chain_id=="B"',
            atom_map=atom_map, nodes=[0, 8],
        )
        print(next(result.rows()))
        print(result.with_partner.summary())
    """
    variants = {
        "variant": (
            variant,
            receptor if variant_receptor is None else variant_receptor,
            partner if variant_partner is None else variant_partner,
            atom_map,
        )
    }
    results, _ = _partner_panel(
        reference, receptor, partner, variants, nodes, n_modes, dense_memory_mib
    )
    return results["variant"]


def _partner_panel(reference, receptor, partner, variants, nodes, n_modes, budget):
    """Compare one or more complexes with a single pair of reference solves."""
    ref, ligand, keep = _partner_axes(reference, receptor, partner)
    receptor_atoms = reference.atom_indices[ref]
    partner_atoms = reference.atom_indices[ligand]
    common = set(receptor_atoms)
    prepared = {}
    map_name = "atom_map" if len(variants) == 1 else "atom_maps"
    for label, (model, receptor_sel, partner_sel, atom_map) in variants.items():
        try:
            other, bound, retained = _partner_axes(model, receptor_sel, partner_sel)
            if type(reference) is not type(model):
                invalid(label, "the same model family as the reference")
            axes = (
                receptor_atoms,
                partner_atoms,
                model.atom_indices[other],
                model.atom_indices[bound],
            )
            mapping = atom_correspondence(
                reference.atom_indices, model.atom_indices, atom_map
            )
            control_map = _role_map(mapping, *axes)
        except ArgumentError as exc:
            exc.add_note(f"Partner fluctuation model: {label}")
            raise
        common.intersection_update(mapping)
        prepared[label] = (model, retained, axes, mapping, control_map)

    reporters = ref if nodes is None else reference._axis(nodes)
    if isinstance(nodes, str):
        reporters = ref[np.isin(ref, reporters)]
    if (
        not np.isin(reporters, ref).all()
        or sum(i in common for i in reference.atom_indices[reporters]) < 2
    ):
        invalid(
            "nodes",
            "reference receptor positions including at least two mapped reporters",
        )

    alignment = None
    if reference._components == 3:
        alignment = ref[np.isin(receptor_atoms, list(common))]
        if len(alignment) < 3:
            invalid(map_name, "at least three mapped receptor atoms for ANM")

    comparisons = {label: {} for label in prepared}
    methods = {label: [] for label in prepared}
    with _without_tracking():
        for context in _CONTEXTS:
            deleted = context == "without_partner"
            original = reference._isolated_subgraph(keep) if deleted else reference
            positions = np.searchsorted(keep, reporters) if deleted else reporters
            fit = (
                np.searchsorted(keep, alignment)
                if deleted and alignment is not None
                else alignment
            )
            try:
                measured = _measure(
                    original, positions, n_modes, budget, "reference", fit
                )
            except (ArgumentError, DegenerateNetworkError, InvalidSpectrumError) as exc:
                exc.add_note(f"Partner fluctuation context: {context}")
                raise
            if fit is not None and len(variants) > 1:
                measured.metadata["alignment_scope"] = "shared_panel"
            if not deleted:
                measured.metadata["retained_coordinate_digest_nm"] = coordinate_digest(
                    reference._coordinates()[keep]
                )
            for label, (model, retained, _, mapping, control_map) in prepared.items():
                try:
                    comparison, used = _compare(
                        original,
                        model._isolated_subgraph(retained) if deleted else model,
                        control_map if deleted else mapping,
                        positions,
                        n_modes,
                        budget,
                        alignment_nodes=fit,
                        reference_measurement=measured,
                    )
                    if deleted:
                        _check_law(
                            comparison.reference_metadata, comparison.variant_metadata
                        )
                    else:
                        comparison.variant_metadata["retained_coordinate_digest_nm"] = (
                            coordinate_digest(model._coordinates()[retained])
                        )
                except (
                    ArgumentError,
                    DegenerateNetworkError,
                    InvalidSpectrumError,
                ) as exc:
                    exc.add_note(
                        f"Partner fluctuation context: {context}, model: {label}"
                    )
                    raise
                comparisons[label][context] = comparison
                methods[label].extend(used)

    results = {}
    for label, (_, _, axes, _, _) in prepared.items():
        result = PartnerFluctuationComparison(
            comparisons[label]["without_partner"],
            comparisons[label]["with_partner"],
            *axes,
            {},
        )
        result._check()
        results[label] = replace(
            result, attribution=record("compare_partner_fluctuations", methods[label])
        )
    return results, [method for used in methods.values() for method in used]
