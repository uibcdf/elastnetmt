"""Compare collective dynamics on homologous sites across a family."""

from collections.abc import Mapping
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.arguments import invalid
from ._private.network_analysis import (
    PerturbationResponse,
    coordinates_axis,
    cross_correlations,
    positions,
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
    aligned, ref = msm.topology.get_sequence_alignment(
        query,
        reference_molecular_system=reference,
    )
    result = np.full(msm.get(reference, n_atoms=True), -1, dtype=np.int64)
    query_pos = reference_pos = 0
    for query_char, ref_char in zip(aligned, ref, strict=True):
        if ref_char != "-" and query_char != "-":
            result[reference_pos] = query_pos
        query_pos += query_char != "-"
        reference_pos += ref_char != "-"
    if reference_pos != len(result) or query_pos != msm.get(query, n_atoms=True):
        invalid("members", f"a one-to-one atom-to-sequence axis for {label!r}")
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
    )
