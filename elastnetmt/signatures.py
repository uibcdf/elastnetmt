"""Compare collective dynamics on homologous sites across a family."""

from collections.abc import Mapping
from dataclasses import dataclass, field

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import read_numeric_archive
from ._private.arguments import invalid
from ._private.network_analysis import (
    PerturbationResponse,
    coordinates_axis,
    cross_correlations,
    positions,
    write_result_archive,
)
from .model import AnisotropicNetworkModel, GaussianNetworkModel

_NETWORKS = {"anm": AnisotropicNetworkModel, "gnm": GaussianNetworkModel}


@dataclass(frozen=True)
class FamilyDynamics:
    """Fluctuation signatures and model similarities in labeled member order."""

    labels: tuple[str, ...]
    reference: str
    atom_maps: tuple[np.ndarray, ...]
    fluctuations: np.ndarray
    mean_fluctuations: np.ndarray
    std_fluctuations: np.ndarray
    rmsip: np.ndarray
    covariance_overlap: np.ndarray
    correlation_mean: np.ndarray | None
    correlation_std: np.ndarray | None
    correlation_counts: np.ndarray | None
    parameters: dict
    attribution: dict
    _aligned_factors: tuple[np.ndarray, ...] = field(
        default=(), repr=False, compare=False
    )


@dataclass(frozen=True)
class SubfamilyDynamics:
    """Pairwise member similarities and their within- and between-group statistics."""

    overlap: np.ndarray
    overlap_std: np.ndarray
    angular_distance: np.ndarray
    angular_distance_std: np.ndarray
    rmsip: np.ndarray
    rmsip_std: np.ndarray
    counts: np.ndarray
    member_overlap: np.ndarray
    member_rmsip: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.subfamily_dynamics@1"
    _arrays = (
        "overlap",
        "overlap_std",
        "angular_distance",
        "angular_distance_std",
        "rmsip",
        "rmsip_std",
        "counts",
        "member_overlap",
        "member_rmsip",
    )

    def contributing_pairs(self, first, second):
        """Return the member labels contributing to a group matrix cell."""
        members = self.parameters["groups"]
        if first not in members or second not in members:
            invalid("groups", "labels in the saved subfamily comparison")
        pairs = []
        for i, left in enumerate(members[first]):
            start = (
                i + int(not self.parameters["include_self"]) if first == second else 0
            )
            pairs.extend((left, right) for right in members[second][start:])
        return tuple(pairs)

    def save(self, path):
        """Save group and member axes, counts, metrics and method references."""
        write_result_archive(
            path,
            {
                "schema": self._schema,
                "angular_unit": "rad",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in self._arrays},
        )

    @classmethod
    def load(cls, path):
        """Read the original group assignment and comparison metrics."""
        arrays, meta = read_numeric_archive(path, cls._schema, cls._arrays)
        params, attribution = meta.get("parameters"), meta.get("attribution")
        groups = params.get("groups") if isinstance(params, dict) else None
        labels = params.get("member_labels") if isinstance(params, dict) else None
        if (
            meta.get("angular_unit") != "rad"
            or not isinstance(attribution, dict)
            or not isinstance(groups, dict)
            or not groups
            or not isinstance(labels, list)
            or not labels
            or not all(isinstance(label, str) for label in labels)
            or len(set(labels)) != len(labels)
            or not all(
                isinstance(value, list)
                and value
                and all(isinstance(x, str) for x in value)
                for value in groups.values()
            )
            or sorted(labels)
            != sorted(member for value in groups.values() for member in value)
            or type(params.get("include_self")) is not bool
            or params.get("metric") not in ("covariance", "hess")
        ):
            invalid("path", "consistent subfamily membership and metric conventions")
        size = len(groups)
        counts = arrays["counts"]
        if (
            counts.shape != (size, size)
            or counts.dtype.kind not in "iu"
            or np.any(counts < 0)
        ):
            invalid("path", "the number of contributing pairs in each subfamily cell")
        population = np.array([len(group) for group in groups.values()])
        expected = np.outer(population, population)
        adjustment = 1 if params["include_self"] else -1
        np.fill_diagonal(expected, population * (population + adjustment) // 2)
        if not np.array_equal(counts, expected):
            invalid("path", "pair counts matching the saved group memberships")
        for name in cls._arrays:
            if name == "counts":
                continue
            values = arrays[name]
            is_member = name.startswith("member_")
            length = len(labels) if is_member else size
            if (
                values.shape != (length, length)
                or values.dtype.kind != "f"
                or np.isinf(values).any()
                or np.any(values < 0)
                or not np.array_equal(
                    np.isnan(values),
                    np.zeros(values.shape, dtype=bool) if is_member else counts == 0,
                )
            ):
                invalid("path", "group and member metrics on their declared axes")
        return cls(**arrays, parameters=params, attribution=attribution)


def _hess_overlaps(factors):
    from . import _rust

    spectral = [np.linalg.svd(factor, full_matrices=False)[:2] for factor in factors]
    overlaps = np.eye(len(spectral))
    for i, (left, sigma_left) in enumerate(spectral):
        for j, (right, sigma_right) in enumerate(spectral[:i]):
            cosines = _rust.covariance(left.T, right.T)
            affinity = sigma_left @ (cosines**2) @ sigma_right
            scale = sigma_left @ sigma_left + sigma_right @ sigma_right
            overlaps[i, j] = overlaps[j, i] = 1 - np.sqrt(
                np.clip(1 - 2 * affinity / scale, 0, 1)
            )
    return overlaps


@signal(tags=["enm", "family"])
@arg_digest()
def compare_subfamilies(
    family, subfamilies, *, metric="covariance", include_self=False, minimum_members=1
):
    """Summarize pairwise overlaps within and between labeled subfamilies.

    Map every member label to one subfamily label. Within a group each
    unordered pair contributes once. Groups smaller than minimum_members
    are excluded. Angular means are computed after arccos on each overlap.
    The Hess metric uses the eigensystems of the covariance projected to the
    shared core. The default covariance metric reuses the stored similarities.
    """
    if not isinstance(family, FamilyDynamics):
        invalid("family", "an existing FamilyDynamics result")
    if (
        not isinstance(subfamilies, Mapping)
        or set(subfamilies) != set(family.labels)
        or any(
            not isinstance(label, str) or not label.strip()
            for label in subfamilies.values()
        )
    ):
        invalid("subfamilies", "one nonempty subfamily label per family member")
    if metric not in ("covariance", "hess"):
        invalid("metric", "covariance or hess")
    if metric == "hess" and not family._aligned_factors:
        invalid("family", "a family result retaining aligned covariance factors")
    groups = {}
    for i, member in enumerate(family.labels):
        groups.setdefault(subfamilies[member], []).append(i)
    groups = {
        label: positions
        for label, positions in groups.items()
        if len(positions) >= minimum_members
    }
    if not groups:
        invalid("minimum_members", "at least one retained subfamily")
    selected = [
        i for i, label in enumerate(family.labels) if subfamilies[label] in groups
    ]
    remap = {old: new for new, old in enumerate(selected)}
    member_rmsip = family.rmsip[np.ix_(selected, selected)]
    member_overlap = (
        family.covariance_overlap[np.ix_(selected, selected)]
        if metric == "covariance"
        else _hess_overlaps([family._aligned_factors[i] for i in selected])
    )
    matrices = (member_overlap, np.arccos(np.clip(member_overlap, 0, 1)), member_rmsip)
    size = len(groups)
    means = np.full((3, size, size), np.nan)
    deviations = np.full_like(means, np.nan)
    counts = np.zeros((size, size), dtype=np.int64)
    axes = [np.array([remap[i] for i in positions]) for positions in groups.values()]
    for i, left in enumerate(axes):
        for j, right in enumerate(axes[: i + 1]):
            subset = (
                np.triu_indices(len(left), k=int(not include_self))
                if i == j
                else slice(None)
            )
            values = [matrix[np.ix_(left, right)][subset] for matrix in matrices]
            counts[i, j] = counts[j, i] = values[0].size
            if values[0].size:
                means[:, i, j] = means[:, j, i] = [value.mean() for value in values]
                deviations[:, i, j] = deviations[:, j, i] = [
                    value.std() for value in values
                ]
    return SubfamilyDynamics(
        means[0],
        deviations[0],
        means[1],
        deviations[1],
        means[2],
        deviations[2],
        counts,
        member_overlap,
        member_rmsip,
        {
            "groups": {
                key: [family.labels[i] for i in value] for key, value in groups.items()
            },
            "member_labels": [family.labels[i] for i in selected],
            "atom_maps": [family.atom_maps[i].tolist() for i in selected],
            "metric": metric,
            "include_self": include_self,
            "minimum_members": minimum_members,
            "family": family.parameters,
        },
        {
            **record(
                "compare_subfamilies",
                ["signdy", *(["hess_overlap"] if metric == "hess" else [])],
            ),
            "family": family.attribution,
        },
    )


@dataclass(frozen=True)
class FamilyPerturbationResponse:
    """Compare individually reusable responses on shared homologous axes."""

    reference: str
    atom_maps: dict[str, np.ndarray]
    responses: dict[str, PerturbationResponse]
    attribution: dict

    def difference(self, member):
        """Subtract the reference response from an aligned member response."""
        if not isinstance(member, str) or member not in self.responses:
            invalid("member", "a label in the family response")
        return self.responses[member].matrix - self.responses[self.reference].matrix


@dataclass(frozen=True)
class _Family:
    reference: str
    selected: dict
    chains: dict
    local_maps: dict
    sources: dict

    @property
    def atom_maps(self):
        return {
            label: self.selected[label][local]
            for label, local in self.local_maps.items()
        }


def _selected_atoms(source, selection, label):
    positions = np.unique(msm.select(source, selection=selection))
    data = msm.get(
        source,
        element="atom",
        selection=positions,
        output_type="dictionary",
        atom_name=True,
        group_index=True,
        chain_index=True,
    )
    if (
        len(positions) < 3
        or np.any(np.asarray(data["atom_name"]) != "CA")
        or len(set(data["group_index"])) != len(positions)
        or len(set(data["chain_index"])) != 1
    ):
        invalid(
            "selection", f"one C-alpha per selected residue in one chain for {label!r}"
        )
    return positions.astype(np.int64, copy=False)


def _homologous_map(query, reference, label):
    report = msm.topology.get_sequence_alignment(
        query,
        reference_molecular_system=reference,
        return_report=True,
    )

    def positions(system, columns):
        groups = msm.get(system, element="atom", group_index=True)
        atoms = {group: i for i, group in enumerate(groups)}
        mapped = [group for group in columns if group is not None]
        if (
            len(atoms) != len(groups)
            or len(mapped) != len(groups)
            or set(mapped) != atoms.keys()
        ):
            invalid("members", f"a one-to-one atom-to-sequence axis for {label!r}")
        return atoms

    query_columns = report["query_indices"]
    reference_columns = report["reference_indices"]
    query_atoms = positions(query, query_columns)
    reference_atoms = positions(reference, reference_columns)
    result = np.full(len(reference_atoms), -1, dtype=np.int64)
    for q, r in zip(query_columns, reference_columns, strict=True):
        if r is not None and q is not None:
            result[reference_atoms[r]] = query_atoms[q]
    return result


def _prepare_family(
    members, selection, member_selections, reference, *, retain_sources=False
):
    if (
        not isinstance(members, Mapping)
        or len(members) < 2
        or any(not isinstance(label, str) or not label for label in members)
    ):
        invalid("members", "at least two uniquely labeled molecular systems")
    if member_selections is not None and (
        not isinstance(member_selections, Mapping)
        or member_selections.keys() - members.keys()
    ):
        invalid("member_selections", "selections keyed by member labels")
    reference = next(iter(members)) if reference is None else reference
    if reference not in members:
        invalid("reference", "a member label")

    selected, chains, sources = {}, {}, {}
    for label, source in members.items():
        system = msm.convert(source, to_form="molsysmt.MolSys", structure_indices=0)
        axis = _selected_atoms(
            system, (member_selections or {}).get(label, selection), label
        )
        selected[label] = axis
        chains[label] = msm.extract(system, selection=axis, structure_indices=0)
        if retain_sources:
            sources[label] = system
    anchor = chains[reference]
    maps = {
        label: np.arange(len(selected[reference]), dtype=np.int64)
        if label == reference
        else _homologous_map(chain, anchor, label)
        for label, chain in chains.items()
    }
    shared = np.logical_and.reduce([mapping >= 0 for mapping in maps.values()])
    if np.count_nonzero(shared) < 3:
        invalid("members", "three or more shared homologous positions")
    local_maps = {label: mapping[shared] for label, mapping in maps.items()}
    return _Family(reference, selected, chains, local_maps, sources)


def _family_cutoff(network_kind, cutoff, n_modes, sparse, solver):
    if sparse and n_modes == "all":
        invalid("n_modes", "a positive mode count for a sparse family comparison")
    if not sparse and solver == "lanczos":
        invalid("solver", "sparse=True when selecting lanczos")
    if cutoff is None:
        return "12 angstroms" if network_kind == "anm" else "7 angstroms"
    return cutoff


def _family_spectrum(
    model, label, n_modes, sparse, solver, eigen_tolerance, max_iterations
):
    if sparse:
        with _without_tracking():
            return model.get_low_modes(
                n_modes,
                eigen_tolerance=eigen_tolerance,
                max_iterations=max_iterations,
                solver=solver,
            )
    if n_modes != "all":
        model._solve()
        values = model._eigenvalues[model._eigenvalues > 0]
        if n_modes < len(values):
            threshold = 32 * np.finfo(float).eps * len(model._eigenvalues) * values[-1]
            if values[n_modes] - values[n_modes - 1] <= threshold:
                invalid(
                    "n_modes",
                    f"a window including the boundary eigenspace for {label!r}",
                )
    return model


def _span(factors):
    basis, values, _ = np.linalg.svd(factors, full_matrices=False)
    limit = np.finfo(float).eps * max(factors.shape) * values[0]
    return basis[:, values > limit]


def _pair_similarities(factors):
    from . import _rust

    size = len(factors)
    rmsip = np.eye(size)
    overlap = np.eye(size)
    bases = [_span(values) for values in factors]
    traces = [np.sum(matrix**2) for matrix in factors]
    for i in range(size):
        for j in range(i):
            cosine = np.linalg.svd(
                _rust.covariance(bases[i].T, bases[j].T),
                compute_uv=False,
            )
            rmsip[i, j] = rmsip[j, i] = np.sqrt(np.mean(np.minimum(cosine, 1.0) ** 2))
            cross = _rust.covariance(factors[i].T, factors[j].T)
            affinity = np.sum(np.linalg.svd(cross, compute_uv=False))
            distance = np.clip(1 - 2 * affinity / (traces[i] + traces[j]), 0, 1)
            overlap[i, j] = overlap[j, i] = 1 - np.sqrt(distance)
    return rmsip, overlap


def _accumulate_correlation(correlation, mean, m2, counts):
    finite = np.isfinite(correlation)
    counts[finite] += 1
    delta = correlation[finite] - mean[finite]
    mean[finite] += delta / counts[finite]
    m2[finite] += delta * (correlation[finite] - mean[finite])


def _reference_core_positions(system, core, selection, name):
    if selection is None:
        return np.arange(len(core), dtype=np.int64)
    if isinstance(selection, str):
        picked = np.flatnonzero(np.isin(core, msm.select(system, selection=selection)))
    else:
        atoms = positions(selection, name)
        if len(np.unique(atoms)) != len(atoms) or not np.isin(atoms, core).all():
            invalid(name, "distinct atom indices on the reference homologous core")
        picked = np.searchsorted(core, atoms)
    if len(picked) == 0:
        invalid(name, "a nonempty selection on the reference homologous core")
    return picked


@signal(tags=["enm", "family", "response"])
@arg_digest()
def family_perturbation_response(
    members,
    sources=None,
    receivers=None,
    *,
    selection='atom_name == "CA"',
    member_selections=None,
    reference=None,
    network_kind="anm",
    cutoff=None,
    n_modes=10,
    normalize=True,
    sparse=False,
    solver="shift-invert",
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Compare PRS on homologous sites in two or more isolated networks.

    Choose sources and receivers on the reference input system. Atom indices
    must belong to the common C-alpha core and preserve their declared order.
    A MolSysMT selection expression keeps the selected sites on the core in
    sequence-alignment order. None uses the whole common core.

    Each member uses the first structure of its full selected chain, including
    unmatched residues. Responses stay mapped to the original systems so they
    can be saved or rendered independently. Isotropic PRS is invariant under
    rigid rotations.
    The returned difference subtracts the reference matrix on the matched
    axes, using the chosen normalization.
    """
    cutoff = _family_cutoff(network_kind, cutoff, n_modes, sparse, solver)
    family = _prepare_family(
        members, selection, member_selections, reference, retain_sources=True
    )
    reference = family.reference
    atom_maps = family.atom_maps
    system = family.sources[reference]
    selected_sources = _reference_core_positions(
        system, atom_maps[reference], sources, "sources"
    )
    selected_receivers = _reference_core_positions(
        system, atom_maps[reference], receivers, "receivers"
    )
    responses = {}
    spectral_methods = set()
    factory = _NETWORKS[network_kind]
    for label, system in family.sources.items():
        atoms = family.selected[label]
        model = factory(
            system,
            selection=f"atom_index in {atoms.tolist()}",
            cutoff=cutoff,
            pbc=False,
        )
        if not np.array_equal(model.atom_indices, atoms):
            invalid("members", f"the prepared atom axis of {label!r}")
        model = _family_spectrum(
            model, label, n_modes, sparse, solver, eigen_tolerance, max_iterations
        )
        if sparse:
            spectral_methods.update(model._solver_citations())
        local = family.local_maps[label]
        responses[label] = model.perturbation_response(
            sources=local[selected_sources],
            receivers=local[selected_receivers],
            n_modes=n_modes,
            normalize=normalize,
        )
    return FamilyPerturbationResponse(
        reference,
        atom_maps,
        responses,
        record(
            "family_perturbation_response",
            [network_kind.upper(), "signdy", "PRS", *sorted(spectral_methods)],
        ),
    )


@signal(tags=["enm", "family", "signatures"])
@arg_digest()
def family_signatures(
    members,
    *,
    selection='atom_name == "CA"',
    member_selections=None,
    reference=None,
    network_kind="anm",
    cutoff=None,
    n_modes=10,
    sparse=False,
    correlations=False,
    solver="shift-invert",
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Compare full member networks on a shared homologous C-alpha core.

    Pass a mapping from labels to MolSysMT systems. MolSysMT extracts each
    chain, aligns its sequence to the reference and superposes ANM members
    using the shared atoms. A reference position belongs to the core if it
    has an aligned residue in every member. Aligned substitutions are kept.
    Eigenmodes come from each complete selected chain, including sites
    outside the common core. Read each output atom map on its input system.
    Fluctuations are unnormalized sums of inverse-eigenvalue-weighted squared
    mode amplitudes on the common core. Correlations normalize the traces of
    covariance blocks. RMSIP and covariance overlap compare the retained
    subspaces and their inverse-eigenvalue-weighted motion, respectively.

    Set sparse=True with a finite cutoff and a positive n_modes to certify
    only the requested window for each member. Use solver="lanczos" for
    unshifted Lanczos. The result reports each member's resolved solver,
    positive mode counts, and sparse certification in parameters.
    """
    cutoff = _family_cutoff(network_kind, cutoff, n_modes, sparse, solver)
    family = _prepare_family(members, selection, member_selections, reference)
    reference = family.reference
    anchor = family.chains[reference]
    shared = family.local_maps[reference]

    factors = []
    fluctuations = []
    member_spectra = {}
    spectral_methods = set()
    if correlations:
        mean, m2 = np.zeros((2, len(shared), len(shared)))
        counts = np.zeros(mean.shape, dtype=np.int64)
    factory = _NETWORKS[network_kind]
    for label, source in family.chains.items():
        local = family.local_maps[label]
        if network_kind == "anm" and label != reference:
            source = msm.structure.least_rmsd_fit(
                source,
                selection_fit=local,
                reference_molecular_system=anchor,
                reference_selection_fit=shared,
                structure_indices=0,
                precision="double",
            )
        model = factory(source, selection="all", cutoff=cutoff, pbc=False)
        model = _family_spectrum(
            model, label, n_modes, sparse, solver, eigen_tolerance, max_iterations
        )
        if sparse:
            spectral_methods.update(model._solver_citations())
        spectrum, available_modes = model._spectral_factors(n_modes)
        member_spectra[label] = {
            "solver": model.solver_used,
            "n_nodes": model.n_nodes,
            "n_modes": spectrum.shape[1],
            "available_modes": available_modes,
            "n_zero_modes": model.n_nodes * model._components - available_modes,
            **(model._spectrum_metadata() if sparse else {}),
        }
        projected = spectrum[coordinates_axis(local, model._components)]
        if not projected.any():
            invalid(
                "members", f"a positive fluctuation on the common axis for {label!r}"
            )
        factors.append(projected)
        fluctuations.append(
            np.sum(projected**2, axis=1)
            .reshape(len(shared), model._components)
            .sum(axis=1)
        )
        if correlations:
            _accumulate_correlation(
                cross_correlations(projected, model._components),
                mean,
                m2,
                counts,
            )
    rmsip, overlap = _pair_similarities(factors)
    if correlations:
        valid = counts > 0
        mean[~valid] = np.nan
        std = np.sqrt(
            np.divide(m2, counts, out=np.full(mean.shape, np.nan), where=valid)
        )
    else:
        mean = std = counts = None
    fluctuations = np.stack(fluctuations)
    return FamilyDynamics(
        tuple(members),
        reference,
        tuple(family.atom_maps.values()),
        fluctuations,
        fluctuations.mean(axis=0),
        fluctuations.std(axis=0),
        rmsip,
        overlap,
        mean,
        std,
        counts,
        {
            "network_kind": network_kind,
            "n_modes": n_modes,
            "sparse": sparse,
            "cutoff": model._model_metadata()["cutoff"],
            "structure_index": 0,
            "member_spectra": member_spectra,
        },
        record(
            "family_signatures",
            [network_kind.upper(), "signdy", *sorted(spectral_methods)],
        ),
        tuple(factors),
    )
