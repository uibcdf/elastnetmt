"""Configurational work from the mode intensities defined by Guarnera and Berezovsky."""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.archive import NumericResultArchive, atom_axis, numeric_digest
from ._private.arguments import component_nodes, invalid, mechanical_quantity
from ._private.contact_graph import graph_digest
from ._pyunitwizard import puw
from .contact_changes import _edited_network
from .model import AnisotropicNetworkModel
from .springs import HinsenSpring, scalar

_GAS_CONSTANT_KJ = 0.00831446261815324
_NEIGHBOR_CURVATURE = 418.4  # 1 kcal/mol/Å² in kJ/mol/nm²


def _check_model(model, argument):
    if type(model) is not AnisotropicNetworkModel or model._network.periodic:
        invalid(argument, "a nonperiodic central-spring ANM")


def _neighborhood(model, cutoff):
    offsets, targets, distances = msm.structure.get_neighbors(
        model.molecular_system,
        selection=model.atom_indices,
        structure_indices=0,
        threshold=cutoff,
        pbc=False,
        output_type="csr",
    )
    origins = np.repeat(np.arange(model.n_nodes), np.diff(offsets))
    cutoff_nm = float(puw.get_value(cutoff, to_unit="nm"))
    keep = (origins < targets) & (puw.get_value(distances, to_unit="nm") < cutoff_nm)
    first, second = origins[keep], targets[keep]
    counts = np.bincount(np.r_[first, second], minlength=model.n_nodes)
    return first, second, counts


def _simple_spectrum(values):
    return (
        values.ndim == 1
        and values.size > 0
        and np.all(values > 0)
        and np.all(np.diff(values) > 0)
        and not np.any(np.isclose(values[:-1], values[1:], rtol=1e-8, atol=0))
    )


def _intensities(window, first, second, size):
    values = window.get_eigenvalues()
    if not _simple_spectrum(values):
        invalid(
            "n_modes",
            "distinct positive eigenvalues for basis-specific mode intensities",
        )
    result = np.empty((size, len(values)))
    for i, mode in enumerate(window.get_modes()):
        displacement = mode[first] - mode[second]
        sq = np.einsum("ij,ij->i", displacement, displacement)
        result[:, i] = _NEIGHBOR_CURVATURE * (
            np.bincount(first, weights=sq, minlength=size)
            + np.bincount(second, weights=sq, minlength=size)
        )
    if not np.isfinite(result).all():
        invalid("model", "finite local mode intensities")
    return values.copy(), result


@dataclass(frozen=True)
class ConfigurationalWork(NumericResultArchive):
    """Local intensities and signed work on one shared original atom axis.

    The intensity arrays have shape (n_nodes, n_modes), in kJ/mol/nm².
    Eigenvalues are the positive normalized ANM eigenvalues. Each set of
    modes is sorted independently by eigenvalue. The model, settings and
    any site restraints are retained in `parameters`.
    """

    node_atoms: np.ndarray
    neighbor_counts: np.ndarray
    reference_eigenvalues: np.ndarray
    variant_eigenvalues: np.ndarray
    reference_intensities: np.ndarray
    variant_intensities: np.ndarray
    temperature_kelvin: float
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.configurational_work@1"
    _units = {
        "intensity": "kJ/mol/nm**2",
        "eigenvalues": "normalized spring units",
        "work": "kJ/mol",
        "temperature": "K",
    }

    @property
    def structure_index(self):
        """Original structure index of the reference ANM."""
        return self.parameters["reference"]["source_frame"]

    @property
    def supported(self):
        """Nodes with positive intensities for every selected mode in both states."""
        return np.all(
            (self.reference_intensities > 0) & (self.variant_intensities > 0), axis=1
        )

    @property
    def work_rt(self):
        """Signed per-node work divided by RT, with NaN for undefined nodes."""
        mask = self.supported
        values = np.full(len(mask), np.nan)
        values[mask] = 0.5 * np.sum(
            np.log(self.variant_intensities[mask])
            - np.log(self.reference_intensities[mask]),
            axis=1,
        )
        return values

    @property
    def work(self):
        """Signed per-node work in kJ/mol, with NaN for undefined nodes."""
        return _GAS_CONSTANT_KJ * self.temperature_kelvin * self.work_rt

    @property
    def spectral_work(self):
        """Global eigenvalue-based work in kJ/mol over the selected mode window."""
        return float(
            0.5
            * _GAS_CONSTANT_KJ
            * self.temperature_kelvin
            * np.sum(
                np.log(self.variant_eigenvalues) - np.log(self.reference_eigenvalues)
            )
        )

    def _digest(self):
        arrays = {f.name: getattr(self, f.name) for f in self._numeric_fields()}
        meta = {k: v for k, v in self.parameters.items() if k != "digest"}
        return numeric_digest([meta, self.attribution], arrays)

    def _check_archive(self):
        if self.parameters.get("digest") != self._digest():
            invalid("path", "unchanged configurational work and source provenance")
        size = len(atom_axis(self.node_atoms))
        count = len(self.reference_eigenvalues)
        counts = self.neighbor_counts
        if (
            counts.shape != (size,)
            or counts.dtype.kind not in "iu"
            or np.any((counts < 0) | (counts >= size))
            or self.temperature_kelvin <= 0
            or not _simple_spectrum(self.reference_eigenvalues)
            or not _simple_spectrum(self.variant_eigenvalues)
            or self.variant_eigenvalues.shape != (count,)
        ):
            invalid(
                "path",
                "complete work axes, bounded neighborhood counts and positive temperature",
            )
        for values in (self.reference_intensities, self.variant_intensities):
            if (
                values.shape != (size, count)
                or np.any(values < 0)
                or np.any(values[counts == 0])
            ):
                invalid("path", "nonnegative local intensities on the saved axes")

    def save(self, path):
        """Save both mode intensity profiles, settings and original method uses."""
        self._check_archive()
        super().save(path)


def _compare(reference, variant, n_modes, cutoff, temperature, budget, intervention):
    _check_model(reference, "reference")
    _check_model(variant, "variant")
    if not np.array_equal(
        reference.atom_indices, variant.atom_indices
    ) or not np.array_equal(reference._coordinates(), variant._coordinates()):
        invalid("variant", "the same ordered atoms and reference coordinates")
    temperature_k = mechanical_quantity(temperature, "temperature", "K")
    cutoff_nm = mechanical_quantity(cutoff, "neighborhood_cutoff", "nm")
    first, second, neighbors = _neighborhood(reference, cutoff)
    with _without_tracking():
        left = reference.solve_modes(n_modes, dense_memory_mib=budget)
        right = variant.solve_modes(n_modes, dense_memory_mib=budget)
        a, unrestrained = _intensities(left, first, second, reference.n_nodes)
        b, restrained = _intensities(right, first, second, reference.n_nodes)
    if a.shape != b.shape:
        invalid("n_modes", "the same positive mode count in both ANMs")
    parameters = {
        "reference": {
            **left._model_metadata(),
            "graph_digest": graph_digest(reference._network.edges, reference._weights),
        },
        "variant": {
            **right._model_metadata(),
            "graph_digest": graph_digest(variant._network.edges, variant._weights),
        },
        "requested_modes": n_modes,
        "neighborhood_cutoff": {"value": cutoff_nm, "unit": "nm", "inclusive": False},
        "site_restraints": intervention,
    }
    methods = [*left._citations(), *right._citations(), "configurational_work"]
    operation = (
        "site_restraint_work"
        if intervention is not None
        else "compare_configurational_work"
    )
    result = ConfigurationalWork(
        reference.atom_indices.copy(),
        neighbors,
        a,
        b,
        unrestrained,
        restrained,
        temperature_k,
        parameters,
        record(operation, methods),
    )
    parameters["digest"] = result._digest()
    return result


@signal(tags=["enm", "anm", "communication"])
@arg_digest()
def compare_configurational_work(
    reference,
    variant,
    *,
    n_modes=10,
    neighborhood_cutoff="11 angstrom",
    temperature="300 kelvin",
    dense_memory_mib=256,
):
    """Compare the configurational work of two ANMs at fixed geometry.

    Both models must have the same ordered original atoms and coordinates.
    The local neighborhood contains nodes closer than `neighborhood_cutoff`.
    For each mode and node, sum the squared vector differences from its
    neighbors as in equation 11 of Guarnera and Berezovsky (2016).
    Equation 16 uses the log ratios of these intensities. The local
    intensity uses the shape of the mode and the neighborhood independently
    of the ANM eigenvalue. The global spectral work uses the eigenvalues
    as in equation 13.

    Supply a positive mode count or `"all"`. The same count applies to
    both states. Repeated eigenvalues within the window are rejected
    because the diagonal local intensities depend on the basis orientation.
    A node with a zero intensity in either state has undefined local work.
    The result gives work in kJ/mol for the supplied absolute temperature.
    """
    return _compare(
        reference,
        variant,
        n_modes,
        neighborhood_cutoff,
        temperature,
        dense_memory_mib,
        None,
    )


def _site_edits(model, sites, alpha):
    if (
        not isinstance(sites, (list, tuple))
        or not sites
        or any(site is None for site in sites)
    ):
        invalid("sites", "one or more explicit model node selections")
    keys = []
    for site in sites:
        axis = model._axis(component_nodes(site, "sites"), "sites")
        if len(axis) < 2:
            invalid("sites", "at least two distinct nodes per binding site")
        keys.append(tuple(sorted(model.atom_indices[axis].tolist())))
    if len(set(keys)) != len(keys):
        invalid("sites", "distinct binding sites")
    counts = Counter(pair for site in keys for pair in combinations(site, 2))
    pairs = np.asarray(sorted(counts), dtype=np.int64)
    distances = msm.structure.get_distances(
        model.molecular_system,
        selection=pairs,
        pairs=True,
        structure_indices=0,
        pbc=False,
    )
    distances_nm = puw.get_value(distances, to_unit="nm")[0]
    # ANM stores the curvature of E0. The coefficient k of the squared
    # distance in equation 7 is half that curvature.
    added = 0.5 * alpha * model._network.spring.weights(distances_nm)
    node_position = {atom: i for i, atom in enumerate(model.atom_indices)}
    weights = model.contact_weights
    edits = {}
    rows = []
    for pair, increment in zip(sorted(counts), added, strict=True):
        i, j = (node_position[atom] for atom in pair)
        before = float(weights[i, j])
        after = before + float(increment) * counts[pair]
        if not np.isfinite(after):
            invalid(
                "stiffening", "finite spring weights after adding all site restraints"
            )
        edits[pair] = after
        rows.append([*pair, before, after])
    return edits, {
        "sites": [list(site) for site in keys],
        "stiffening": alpha,
        "contact_weights": rows,
    }


@signal(tags=["enm", "anm", "communication"])
@arg_digest()
def site_restraint_work(
    model,
    sites,
    *,
    stiffening=100.0,
    n_modes=10,
    neighborhood_cutoff="11 angstrom",
    temperature="300 kelvin",
    dense_memory_mib=256,
):
    """Calculate configurational work after harmonic restraints within binding sites.

    Use a nonperiodic Cα ANM with `HinsenSpring`. A binding site is a
    MolSysMT selection string or zero-based model positions. Supply a
    list of sites. For each pair within a site add `stiffening` times
    half of the underlying Hinsen curvature, following the energy
    convention of equations 7 and 8. Pairs beyond the base model cutoff
    are included in the site restraint. Distinct overlapping sites add
    contributions independently. Coordinates and the original ANM are unchanged.

    Results follow the mode, neighborhood, and temperature conventions
    of `compare_configurational_work`.
    """
    _check_model(model, "model")
    if not isinstance(model._network.spring, HinsenSpring):
        invalid("spring", "a prepared HinsenSpring model for the site restraint recipe")
    names = msm.get(
        model.molecular_system, selection=model.atom_indices, atom_name=True
    )
    if not np.all(np.asarray(names) == "CA"):
        invalid("model", "an ANM built on Cα atoms")
    alpha = scalar(stiffening, "stiffening")
    if alpha <= 0:
        invalid("stiffening", "a positive multiplier")
    edits, intervention = _site_edits(model, sites, alpha)
    return _compare(
        model,
        _edited_network(model, edits),
        n_modes,
        neighborhood_cutoff,
        temperature,
        dense_memory_mib,
        intervention,
    )
