"""Match complete, length-bounded spanning-tree searches on two molecular GNMs."""

from copy import deepcopy
from dataclasses import dataclass
from math import exp, fsum, inf
from os import PathLike

import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.archive import atom_axis, numeric_digest, read_numeric_archive
from ._private.arguments import invalid
from ._private.contact_graph import atom_correspondence
from ._private.network_analysis import write_result_archive
from .spanning_trees import SpanningTreeStatistics, _conditional_probabilities, _entropy

_ROLES = ("reference", "variant")


def _read(value, name):
    if isinstance(value, (str, PathLike)):
        return SpanningTreeStatistics.load(value)
    if not isinstance(value, SpanningTreeStatistics):
        invalid(name, "a spanning-tree search result or its NPZ archive")
    value._check_archive()
    return deepcopy(value)


def _domain(data):
    search = data.path_search
    if search is None:
        invalid("paths", "two complete searches from find_spanning_tree_paths")
    endpoints = tuple(
        int(data.node_atoms[search[key]]) for key in ("source_node", "target_node")
    )
    return endpoints, set(data.node_atoms[search["nodes"]].tolist())


def _match(reference, variant, atom_map):
    first, eligible = _domain(reference)
    second, other = _domain(variant)
    mapping = atom_correspondence(reference.node_atoms, variant.node_atoms, atom_map)
    if tuple(mapping.get(atom) for atom in first) != second:
        invalid("atom_map", "the same mapped endpoints in the same order")
    if reference.path_search["max_path_nodes"] != variant.path_search["max_path_nodes"]:
        invalid("max_path_nodes", "equal maximum path lengths on both graphs")
    if any((a in eligible) != (b in other) for a, b in mapping.items()):
        invalid("nodes", "the same search eligibility for each mapped atom pair")
    return mapping


def _map_path(path, mapping):
    if all(atom in mapping for atom in path):
        return tuple(mapping[atom] for atom in path)
    return None


def _score(result, path, index):
    if path is None:
        return None, None
    if index is None:
        return 0.0, -inf
    value = float(result.path_log_probabilities[index])
    return exp(value), value


def _support(result, shared, unmapped):
    logs = result.path_log_probabilities[shared]
    return dict(
        coverage=result.covered_probability,
        shared_coverage=min(1.0, fsum(map(exp, logs))),
        shared_conditional_entropy=_entropy(_conditional_probabilities(logs)),
        unmapped_probability=min(
            1.0, fsum(map(exp, result.path_log_probabilities[unmapped]))
        ),
    )


@dataclass(frozen=True)
class SpanningTreePathComparison:
    """Matched routes with both source searches, their atom map and credits.

    Attributes
    ----------
    reference, variant : SpanningTreeStatistics
        Original searches, including their settings and absolute probabilities.
    atom_map : dict
        One-to-one original atom indices from reference to variant.
    """

    reference: SpanningTreeStatistics
    variant: SpanningTreeStatistics
    atom_map: dict

    _schema = "elastnetmt.spanning_tree_path_comparison@1"

    @property
    def attribution(self):
        """References from the two searches, without recording new method uses."""
        items = {}
        for result in (self.reference, self.variant):
            for item in result.attribution["references"]:
                items.setdefault(item["id"], item)
        return dict(
            operation="compare_spanning_tree_paths", references=list(items.values())
        )

    def _aligned(self):
        # The lengths and mapped search domains agree. A missing mapped path
        # therefore requires a missing edge, even when the node order changed.
        other = {
            tuple(row.tolist()): j for j, row in enumerate(self.variant.path_atoms)
        }
        for i, row in enumerate(self.reference.path_atoms):
            ref = tuple(row.tolist())
            var = _map_path(ref, self.atom_map)
            if var is None:
                yield ref, None, i, None, "unmapped_reference"
            else:
                j = other.pop(var, None)
                yield ref, var, i, j, "lost" if j is None else "shared"
        inverse = {b: a for a, b in self.atom_map.items()}
        for var, j in other.items():
            ref = _map_path(var, inverse)
            yield ref, var, None, j, "unmapped_variant" if ref is None else "gained"

    def rows(self):
        """Yield the route union in reference order followed by variant extras.

        Paths use original atom indices. A lost or gained mapped path has
        zero probability on the graph missing a spring. Unmapped paths
        retain their measured side and have no paired delta. Natural log
        probabilities distinguish numerical underflow from an absent path.
        """
        for ref, var, i, j, status in self._aligned():
            before, log_before = _score(self.reference, ref, i)
            after, log_after = _score(self.variant, var, j)
            paired = ref is not None and var is not None
            yield dict(
                reference_path=ref,
                variant_path=var,
                status=status,
                reference_probability=before,
                variant_probability=after,
                delta=after - before if paired else None,
                reference_log_probability=log_before,
                variant_log_probability=log_after,
                log_ratio=log_after - log_before if paired else None,
            )

    def summary(self):
        """Count each status and report total, shared and unmapped probability.

        The two shared conditional entropies use exactly the same paths in
        each model and are in nats. They are None when no path is shared.
        """
        counts = dict(
            shared=0, lost=0, gained=0, unmapped_reference=0, unmapped_variant=0
        )
        shared_ref, shared_var, unmapped_ref, unmapped_var = [], [], [], []
        for _, _, i, j, status in self._aligned():
            counts[status] += 1
            if status == "shared":
                shared_ref.append(i)
                shared_var.append(j)
            elif status == "unmapped_reference":
                unmapped_ref.append(i)
            elif status == "unmapped_variant":
                unmapped_var.append(j)
        return dict(
            **counts,
            reference=_support(self.reference, shared_ref, unmapped_ref),
            variant=_support(self.variant, shared_var, unmapped_var),
        )

    def save(self, path):
        """Save both validated searches and bind the map to their identities."""
        mapping = _match(self.reference, self.variant, self.atom_map)
        pairs = np.asarray(sorted(mapping.items()), dtype=np.int64)
        arrays = {"atom_pairs": pairs}
        meta = {"schema": self._schema}
        for role in _ROLES:
            data = getattr(self, role)
            data._check_archive()
            fields, meta[role] = data._archive_data()
            arrays.update({f"{role}_{key}": value for key, value in fields.items()})
        meta["digest"] = numeric_digest(meta, arrays)
        write_result_archive(path, meta, **arrays)

    @classmethod
    def load(cls, path):
        """Restore the searches without enumerating paths or solving either GNM."""
        keys = [field.name for field in SpanningTreeStatistics._numeric_fields()]
        names = ["atom_pairs", *(f"{role}_{key}" for role in _ROLES for key in keys)]
        arrays, meta = read_numeric_archive(path, cls._schema, names)
        digest = meta.pop("digest", None)
        try:
            unchanged = digest == numeric_digest(meta, arrays)
        except (TypeError, ValueError):
            unchanged = False
        if not unchanged:
            invalid("path", "unchanged searches, atom map and attribution")
        pairs = arrays["atom_pairs"]
        if pairs.ndim != 2 or pairs.shape[1] != 2:
            invalid("path", "paired original atom indices")
        mapping = dict(
            zip(*(atom_axis(side).tolist() for side in pairs.T), strict=True)
        )
        results = {}
        for role in _ROLES:
            fields = {key: arrays[f"{role}_{key}"] for key in keys}
            results[role] = SpanningTreeStatistics._from_archive(fields, meta.get(role))
        return cls(**results, atom_map=_match(**results, atom_map=mapping))


@signal(tags=["enm", "gnm", "communication", "comparison"])
@arg_digest()
def compare_spanning_tree_paths(reference, variant, *, atom_map=None):
    """Compare two complete searches between corresponding GNM sites.

    Parameters
    ----------
    reference, variant : SpanningTreeStatistics or str
        Results of ``find_spanning_tree_paths`` or their NPZ archives. Both
        searches must use the same path length bound, ordered endpoints
        and eligibility for mapped nodes. Spring laws and contacts can differ.
    atom_map : dict, optional
        Original reference atom indices mapped one-to-one to original variant
        atom indices. Omit unresolved pairs. Omitting the map asserts identical
        indexing and requires identical sets of node atoms.

    Returns
    -------
    SpanningTreePathComparison
        Per-path probabilities and signed variant minus reference changes,
        support counts and conditional entropies on common paths.

    Notes
    -----
    Explicit path lists cannot establish the absence of unqueried routes.
    This comparison accepts complete bounded searches only. Their original
    method credits travel with the result.
    """
    reference = _read(reference, "reference")
    variant = _read(variant, "variant")
    mapping = _match(reference, variant, atom_map)
    return SpanningTreePathComparison(reference, variant, mapping)
