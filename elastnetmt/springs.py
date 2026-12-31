"""Spring laws for Gaussian and anisotropic elastic networks."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from sys import modules

import numpy as np

from ._private.arguments import dimensionless_weights, integer, invalid, length
from ._private.smonitor import ArgumentError
from ._pyunitwizard import puw


@dataclass(frozen=True)
class InversePowerSpring:
    """Use scale * (reference_distance / distance)**exponent on every edge.

    Weights are dimensionless. Use cutoff="all" for a parameter-free network.
    """

    exponent: float = 2.0
    reference_distance: object = "1 angstrom"
    scale: float = 1.0

    def weights(self, distances):
        reference = length(self.reference_distance, "reference_distance")
        reference_nm = puw.get_value(reference, to_unit="nm")
        exponent = scalar(self.exponent, "exponent")
        scale = scalar(self.scale, "scale")
        if reference_nm <= 0 or scale <= 0 or exponent < 0:
            invalid("spring", "positive reference and scale and a nonnegative exponent")
        with np.errstate(over="ignore", under="ignore"):
            return scale * (reference_nm / distances) ** exponent


def scalar(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, float, np.integer, np.floating)
    ):
        invalid(name, "a finite real scalar")
    if not np.isfinite(value):
        invalid(name, "a finite real scalar")
    return float(value)


def edge_weights(spring, distances, atom_pairs, molecular_system):
    """Evaluate a spring law on prepared contact lengths and source atom pairs."""
    if isinstance(spring, (HinsenSpring, InversePowerSpring, MultiscaleSpring)):
        weights = spring.weights(distances)
    elif isinstance(spring, SequenceSpring):
        weights = spring.weights(molecular_system, atom_pairs)
    elif isinstance(spring, _PreparedSpringWeights):
        weights = spring.weights(distances, atom_pairs)
    elif callable(spring):
        weights = spring(puw.quantity(distances.copy(), "nm"), atom_pairs.copy())
        weights = dimensionless_weights(weights, "spring")
        try:
            weights = np.array(weights, dtype=float, copy=True)
        except (TypeError, ValueError):
            invalid("spring", "a real weight for each edge")
    else:
        value = scalar(spring, "spring")
        if value <= 0:
            invalid("spring", "a positive uniform spring weight")
        weights = np.full(len(distances), value)
    if (
        weights.shape != distances.shape
        or np.any(~np.isfinite(weights))
        or np.any(weights < 0)
    ):
        invalid("spring", "one finite nonnegative weight per edge")
    return weights


@dataclass(frozen=True)
class HinsenSpring:
    """Use the Cα spring curvature fitted by Hinsen and colleagues.

    The input to `weights` is a numeric distance array in nm. The
    reference scale for the model weights is 1 kJ/mol/nm². A separate
    ANM cutoff chooses the candidate pairs. The model in Guarnera and
    Berezovsky (2016) uses 25 Å. The original Amber94 parameterization
    uses a linear branch below 4 Å and inverse sixth power above it.
    Reject distances at which the linear curvature is nonpositive.
    """

    scale: float = 1.0

    def parameters(self):
        scale = scalar(self.scale, "scale")
        if scale <= 0:
            invalid("scale", "a positive Hinsen spring scale")
        return {"kind": "hinsen", "scale": scale, "reference_unit": "kJ/mol/nm**2"}

    def weights(self, distances):
        scale = self.parameters()["scale"]
        short = distances < 0.4
        weights = np.empty_like(distances, dtype=float)
        weights[short] = 860000.0 * distances[short] - 239000.0
        weights[~short] = 128.0 / distances[~short] ** 6
        if np.any(weights <= 0.0):
            invalid("coordinates", "positive Hinsen curvatures above 239/860 nm")
        return scale * weights


@dataclass(frozen=True)
class MultiscaleSpring:
    """Nonnegative sum of exponential or Lorentz distance kernels."""

    length_scales: tuple
    scales: tuple
    exponent: float = 2.0
    kernel: str = "exponential"

    def parameters(self):
        lengths = [
            float(puw.get_value(length(value, "length_scales"), to_unit="nm"))
            for value in self.length_scales
        ]
        weights = [scalar(value, "scales") for value in self.scales]
        exponent = scalar(self.exponent, "exponent")
        if (
            not lengths
            or len(lengths) != len(weights)
            or min(lengths) <= 0
            or min(weights) < 0
            or max(weights) <= 0
            or exponent <= 0
            or self.kernel not in ("exponential", "lorentz")
        ):
            invalid(
                "spring",
                "positive length scales and exponent, nonnegative kernel weights and a supported kernel",
            )
        return {
            "kind": "multiscale",
            "length_scales": {"value": lengths, "unit": "nm"},
            "scales": weights,
            "exponent": exponent,
            "kernel": self.kernel,
        }

    def weights(self, distances):
        parameters = self.parameters()
        result = np.zeros(len(distances))
        for radius, weight in zip(
            parameters["length_scales"]["value"], parameters["scales"], strict=True
        ):
            with np.errstate(over="ignore"):
                power = (distances / radius) ** parameters["exponent"]
            basis = np.exp(-power) if self.kernel == "exponential" else 1 / (1 + power)
            result += weight * basis
        return result


def _peptide_group_links(molecular_system, argument):
    """Select directed peptide links from the bonds assigned by MolSysMT."""
    import molsysmt as msm

    state = (
        "reference"
        if msm.get(molecular_system, n_chemical_states=True) == 1
        else "structure"
    )
    data = msm.get(
        molecular_system,
        element="atom",
        chemical_state=state,
        atom_name=True,
        group_index=True,
        chain_index=True,
        inner_bonded_atom_pairs=True,
        output_type="dictionary",
    )
    if any(value is None for value in data.values()):
        invalid(
            argument, "assigned peptide bonds and their residue and chain identities"
        )
    names = np.asarray(data["atom_name"])
    groups = np.asarray(data["group_index"])
    chains = np.asarray(data["chain_index"])
    i, j = np.asarray(data["inner_bonded_atom_pairs"], dtype=np.int64).reshape(-1, 2).T
    reversed_link = (names[i] == "N") & (names[j] == "C")
    carbon = np.where(reversed_link, j, i)
    nitrogen = np.where(reversed_link, i, j)
    peptide = (
        (names[carbon] == "C")
        & (names[nitrogen] == "N")
        & (groups[carbon] != groups[nitrogen])
        & (chains[carbon] == chains[nitrogen])
    )
    links = np.column_stack((groups[carbon[peptide]], groups[nitrogen[peptide]]))
    return groups, np.unique(links.astype(np.int64, copy=False), axis=0)


@dataclass(frozen=True, kw_only=True)
class _PreparedSpringWeights:
    parameters: dict
    methods: tuple


@dataclass(frozen=True, kw_only=True)
class _TopologySpringWeights(_PreparedSpringWeights):
    atom_groups: np.ndarray

    def on_atom_axis(self, source_atoms, source_frame, *, extra_atoms=0):
        """Retain the source group graph and reindex only the atom lookup."""
        groups = self.atom_groups[source_atoms]
        group_indices = [
            int(group) if group is not None and group >= 0 else None for group in groups
        ]
        return replace(
            self,
            atom_groups=np.pad(groups, (0, extra_atoms), constant_values=-1),
            parameters={
                **self.parameters,
                "source_topology": {
                    "structure_index": int(source_frame),
                    "atom_indices": source_atoms.tolist() + [None] * extra_atoms,
                    "spring_group_indices": group_indices + [None] * extra_atoms,
                },
            },
        )


@dataclass(frozen=True, kw_only=True)
class FootprintSpring:
    """Distribute a fixed extra weight over existing contacts within a site.

    Supply at least two distinct zero-based source `atom_indices`, all
    selected as network nodes. Each edge starts at positive `base_scale`.
    Divide nonnegative `added_weight` evenly across the unordered edges
    with both ends in the footprint. Both weights are dimensionless.
    A positive increment requires an internal edge on each rebuild.

    This generalizes the AlloMT partner control. Matching a sum of spring
    weights alone leaves the directional response unconstrained.
    """

    atom_indices: tuple[int, ...]
    added_weight: float
    base_scale: float = 1.0

    def __post_init__(self):
        try:
            atoms = tuple(integer(i, "atom_indices") for i in self.atom_indices)
        except TypeError:
            invalid("atom_indices", "a sequence of source atom indices")
        if len(atoms) < 2 or len(set(atoms)) != len(atoms):
            invalid("atom_indices", "at least two distinct source atom indices")
        extra = scalar(self.added_weight, "added_weight")
        base = scalar(self.base_scale, "base_scale")
        if extra < 0 or base <= 0:
            invalid("spring", "nonnegative added_weight and positive base_scale")
        object.__setattr__(self, "atom_indices", tuple(sorted(atoms)))
        object.__setattr__(self, "added_weight", extra)
        object.__setattr__(self, "base_scale", base)

    def _prepare(self, nodes):
        if not np.isin(self.atom_indices, nodes).all():
            invalid("atom_indices", "footprint atoms selected as network nodes")
        return _FootprintWeights(
            atoms=self.atom_indices,
            parameters=dict(
                kind="footprint",
                atom_indices=list(self.atom_indices),
                added_weight=self.added_weight,
                base_scale=self.base_scale,
            ),
            methods=("footprint",),
        )


@dataclass(frozen=True, kw_only=True)
class _FootprintWeights(_PreparedSpringWeights):
    atoms: tuple[int, ...]

    def weights(self, distances, atom_pairs):
        internal = np.isin(atom_pairs, self.atoms).all(axis=1)
        count = np.count_nonzero(internal)
        extra = self.parameters["added_weight"]
        if not count and extra:
            invalid("spring", "an internal footprint edge for positive added_weight")
        weights = np.full(len(distances), self.parameters["base_scale"])
        if count:
            weights[internal] += extra / count
        return weights

    def on_atom_axis(self, source_atoms, source_frame, *, extra_atoms=0):
        # Augmented environment copies never inherit the receptor patch.
        local = np.flatnonzero(np.isin(source_atoms, self.atoms))
        if len(local) != len(self.atoms):
            invalid("spring", "all footprint atoms on the reassembled axis")
        return replace(
            self,
            atoms=tuple(local.tolist()),
            parameters={
                **self.parameters,
                "source_topology": {
                    "structure_index": int(source_frame),
                    "atom_indices": source_atoms.tolist() + [None] * extra_atoms,
                },
            },
        )


@dataclass(frozen=True, kw_only=True)
class AtomicContactSpring:
    """Project atomic neighbours onto a network with one node per group.

    Give the model `cutoff="all"` so that a long distance between node
    atoms cannot suppress a contact between their groups. The separate
    `cutoff` here is an inclusive positive length between contributing
    atoms. `selection` is a MolSysMT expression for those atoms on the
    model structure. Only groups with a model node contribute. Each must
    supply at least one atom. Resolve alternate locations before modelling.

    Use `weighting="count"` for the number of unordered atom pairs per
    edge or `"binary"` for their presence. Both include covalently linked
    groups, omit within-group pairs and multiply by dimensionless `scale`.
    The model's periodic policy applies. Rebuild from the complete system
    when coordinates change. Node-only reassembly loses the contact atoms.

    This is an adaptation of the contact-count idea in Erman (2022),
    DOI 10.1088/1478-3975/ac50ba. The atom and cutoff choices are explicit.
    """

    cutoff: object
    selection: str = 'atom_type != "H" and atom_type != "D"'
    weighting: str = "count"
    scale: float = 1.0

    def _prepare(self, molecular_system, network):
        import molsysmt as msm

        from ._private.arguments import text

        if not isinstance(network.cutoff, str) or network.cutoff != "all":
            invalid("cutoff", 'model cutoff="all" for atomic contact springs')
        threshold = length(self.cutoff, "cutoff")
        cutoff_nm = float(puw.get_value(threshold, to_unit="nm"))
        scale = scalar(self.scale, "scale")
        if cutoff_nm <= 0 or scale <= 0:
            invalid("spring", "a positive atomic cutoff and scale")
        if text(self.weighting, "weighting") not in ("binary", "count"):
            invalid("weighting", "binary or count")

        groups = np.asarray(msm.get(molecular_system, element="atom", group_index=True))
        nodes = network.atom_indices
        if (
            groups.ndim != 1
            or groups.dtype.kind not in "iu"
            or (groups[nodes] < 0).any()
        ):
            invalid("molecular_system", "assigned group indices for the model nodes")
        if len(np.unique(groups[nodes])) != len(nodes):
            invalid("selection", "one node per group for atomic contact springs")
        selected = msm.select(
            molecular_system, selection=text(self.selection, "selection")
        )
        atoms = np.intersect1d(
            selected, np.flatnonzero(np.isin(groups, groups[nodes]))
        ).astype(np.int64)
        if len(np.unique(groups[atoms])) != len(nodes):
            invalid("selection", "at least one contributing atom per modeled group")
        counts, provider = _group_counts(
            molecular_system, atoms, groups[nodes], groups[atoms], threshold, network
        )
        if self.weighting == "binary":
            counts = counts > 0
        node_axis = np.full(len(groups), -1, dtype=np.int64)
        node_axis[nodes] = np.arange(len(nodes))
        return _AtomicContactWeights(
            atom_groups=groups,
            parameters={
                "kind": "atomic_contacts",
                "contact_provider": provider,
                "cutoff": {"value": cutoff_nm, "unit": "nm"},
                "weighting": self.weighting,
                "scale": scale,
                "selection": self.selection,
                "contributing_atom_indices": atoms.tolist(),
            },
            methods=("atomic_contacts", f"molsysmt:{msm.__version__}"),
            node_axis=node_axis,
            matrix=scale * counts,
        )


def _group_counts(source, atoms, node_groups, atom_groups, threshold, network):
    """Map unordered group totals to the model axis without re-counting them."""
    import molsysmt as msm

    counts = np.zeros((len(node_groups), len(node_groups)), dtype=np.int64)
    order = np.argsort(node_groups)
    ordered = node_groups[order]
    measure = getattr(msm.structure, "get_group_contacts", None)
    if measure is None:
        # Pre-#790 MolSysMT. Never retry an error in a present provider.
        owners = order[np.searchsorted(ordered, atom_groups)]
        i, j, _ = _atomic_pairs(source, atoms, owners, threshold, network)
        np.add.at(counts, (i, j), 1)
        counts += counts.T
        return counts, "molsysmt.structure.get_neighbors"
    report = measure(
        source,
        selection=atoms,
        structure_indices=0,
        threshold=threshold,
        pbc=network.periodic,
    )
    if (
        report.get("schema") != "molsysmt.group_contacts@1"
        or report["directed"]
        or report["pbc"] != network.periodic
        or len(report["structures"]) != 1
        or report["structures"][0]["structure_index"] != 0
        or len(report["unassigned_atom_indices"]["A"])
    ):
        invalid("molecular_system", "a single unordered MolSysMT group contact report")
    row = report["structures"][0]
    pairs = np.asarray(row["group_pairs"])
    weights = np.asarray(row["counts"])
    if (
        weights.ndim != 1
        or weights.dtype.kind not in "iu"
        or pairs.shape != (weights.size, 2)
        or pairs.dtype.kind not in "iu"
        or np.any(weights <= 0)
        or np.any(pairs[:, 0] >= pairs[:, 1])
        or not np.isin(pairs, ordered).all()
        or len(np.unique(pairs, axis=0)) != len(pairs)
    ):
        invalid("molecular_system", "unique group pairs and positive contact counts")
    i, j = order[np.searchsorted(ordered, pairs)].T
    counts[i, j] = counts[j, i] = weights
    return counts, "molsysmt.structure.get_group_contacts"


def _atomic_pairs(molecular_system, atoms, owners, threshold, network):
    """Return every unordered atomic contact between distinct network nodes."""
    import molsysmt as msm

    offsets, targets, distances = msm.structure.get_neighbors(
        molecular_system,
        selection=atoms,
        structure_indices=0,
        threshold=threshold,
        pbc=network.periodic,
        output_type="csr",
    )
    origin = np.repeat(owners, np.diff(offsets))
    target = owners[targets]
    # The symmetric CSR lists both orientations. Omit contacts within a node.
    keep = origin < target
    return origin[keep], target[keep], distances[keep]


@dataclass(frozen=True, kw_only=True)
class AtomicDistanceSpring:
    """Sum distance kernels over atomic contacts assigned to each model edge.

    The model must use ``cutoff="all"``. This law uses its own inclusive
    atomic cutoff and the model's periodic policy. An atom pair at distance
    r contributes ``scale * exp(-(r / decay_length)**exponent)``.
    The sum is dimensionless and excludes pairs assigned to the same node.

    Each group represented by a single coarse node contributes the atoms
    in ``selection``. Use ``atomistic_selection`` to identify model nodes
    that each contribute only their own atom, for example ligand heavy atoms.
    Other atoms of an atomistic group do not contribute. A group can be
    represented entirely by atomistic nodes or by one coarse node.
    Resolve alternate locations before modelling. A different structure or
    node set requires the complete source system.

    ANM places the spring along the representative node displacement.
    The distance kernel is evaluated on the contributing atomic pairs.
    The use of virtual atomic sites is inspired by Kaynak, Findik and Doruker,
    DOI 10.1021/acs.jpcb.7b10325. The exponential law is an explicit choice
    for this model.
    """

    cutoff: object
    decay_length: object
    exponent: float = 2.0
    scale: float = 1.0
    selection: str = 'atom_type != "H" and atom_type != "D"'
    atomistic_selection: str | None = None

    def _prepare(self, molecular_system, network):
        import molsysmt as msm

        from ._private.arguments import text

        if not isinstance(network.cutoff, str) or network.cutoff != "all":
            invalid("cutoff", 'model cutoff="all" for atomic distance springs')
        threshold = length(self.cutoff, "cutoff")
        cutoff_nm = float(puw.get_value(threshold, to_unit="nm"))
        if cutoff_nm <= 0:
            invalid("cutoff", "a positive cutoff between contributing atoms")
        scale = scalar(self.scale, "scale")
        if scale <= 0:
            invalid("scale", "a positive scale")
        kernel = MultiscaleSpring(
            (self.decay_length,), (scale,), exponent=self.exponent
        )
        kernel_settings = kernel.parameters()

        nodes = network.atom_indices
        selection = text(self.selection, "selection")
        contributors = np.asarray(
            msm.select(molecular_system, selection=selection), dtype=np.int64
        )
        atomistic = np.empty(0, dtype=np.int64)
        if self.atomistic_selection is not None:
            atomistic = np.asarray(
                msm.select(
                    molecular_system,
                    selection=text(self.atomistic_selection, "atomistic_selection"),
                ),
                dtype=np.int64,
            )
            if not len(atomistic) or not np.isin(atomistic, nodes).all():
                invalid("atomistic_selection", "a nonempty subset of model atoms")
            if not np.isin(atomistic, contributors).all():
                invalid("selection", "all atomistic nodes among contributing atoms")

        groups = np.asarray(msm.get(molecular_system, element="atom", group_index=True))
        if groups.ndim != 1 or groups.dtype.kind not in "iu":
            invalid("molecular_system", "integer group assignments")
        coarse = np.flatnonzero(~np.isin(nodes, atomistic))
        coarse_groups = groups[nodes[coarse]]
        if np.any(coarse_groups < 0) or len(np.unique(coarse_groups)) != len(coarse):
            invalid("selection", "one coarse model node per assigned group")
        if np.isin(coarse_groups, groups[atomistic]).any():
            invalid(
                "atomistic_selection", "separate groups for atomistic and coarse nodes"
            )

        owner = np.full(len(groups), -1, dtype=np.int64)
        coarse_atoms = contributors[np.isin(groups[contributors], coarse_groups)]
        order = np.argsort(coarse_groups)
        positions = np.searchsorted(coarse_groups[order], groups[coarse_atoms])
        owner[coarse_atoms] = coarse[order[positions]]
        atomistic_positions = np.flatnonzero(np.isin(nodes, atomistic))
        owner[nodes[atomistic_positions]] = atomistic_positions
        atoms = np.flatnonzero(owner >= 0)
        if len(np.unique(owner[atoms])) != len(nodes):
            invalid("selection", "at least one contributing atom per model node")

        origin, target, distances = _atomic_pairs(
            molecular_system, atoms, owner[atoms], threshold, network
        )
        contributions = kernel.weights(puw.get_value(distances, to_unit="nm"))
        weights = np.zeros((len(nodes), len(nodes)))
        np.add.at(weights, (origin, target), contributions)
        weights += weights.T
        node_axis = np.full(len(groups), -1, dtype=np.int64)
        node_axis[nodes] = np.arange(len(nodes))
        return _AtomicContactWeights(
            atom_groups=groups,
            node_axis=node_axis,
            matrix=weights,
            parameters={
                "kind": "atomic_distance",
                "cutoff": {"value": cutoff_nm, "unit": "nm"},
                "distance_kernel": kernel_settings,
                "selection": selection,
                "atomistic_selection": self.atomistic_selection,
                "atomistic_atom_indices": atomistic.tolist(),
                "contributing_atom_indices": atoms.tolist(),
            },
            methods=("respec_background", "multiscale_springs"),
        )


@dataclass(frozen=True, kw_only=True)
class _AtomicContactWeights(_TopologySpringWeights):
    node_axis: np.ndarray
    matrix: np.ndarray

    def weights(self, distances, atom_pairs):
        if np.any(atom_pairs >= len(self.node_axis)) or np.any(
            self.node_axis[atom_pairs] < 0
        ):
            invalid("spring", "the original atomic contact nodes without augmentation")
        first, second = self.node_axis[atom_pairs].T
        return self.matrix[first, second]

    def on_atom_axis(self, source_atoms, source_frame, *, extra_atoms=0):
        invalid("spring", "a fresh atomic contact network from the complete structure")


@dataclass(frozen=True)
class SequenceSpring:
    """Reinforce contacts separated by a short covalent peptide path.

    The short-range factor multiplies base_scale when the two residues are
    connected by at most max_separation peptide bonds. Paths follow explicit
    C–N connectivity within a chain. All weights are dimensionless.
    """

    short_range_factor: float = 10.0
    max_separation: int = 1
    base_scale: float = 1.0

    def weights(self, molecular_system, atom_pairs):
        return self._prepare(molecular_system).weights(None, atom_pairs)

    def _prepare(self, molecular_system):
        from ._private.arguments import integer

        base = scalar(self.base_scale, "base_scale")
        factor = scalar(self.short_range_factor, "short_range_factor")
        separation = integer(self.max_separation, "max_separation", 1)
        if base <= 0 or factor <= 0:
            invalid("spring", "positive sequence spring factors")
        groups, local = _peptide_separations(molecular_system, separation)
        if not local:
            invalid("spring", "at least one assigned inter-residue peptide bond")
        return _SequenceWeights(
            atom_groups=groups,
            parameters={
                "kind": "peptide_path",
                "short_range_factor": factor,
                "max_separation": separation,
                "base_scale": base,
            },
            methods=("sequence",),
            near_groups=set(local),
            base_scale=base,
            short_range_factor=factor,
        )


@dataclass(frozen=True, kw_only=True)
class _SequenceWeights(_TopologySpringWeights):
    near_groups: set
    base_scale: float
    short_range_factor: float

    def weights(self, distances, atom_pairs):
        weights = np.full(len(atom_pairs), self.base_scale)
        near = np.array(
            [tuple(pair) in self.near_groups for pair in self.atom_groups[atom_pairs]],
            dtype=bool,
        )
        weights[near] *= self.short_range_factor
        return weights


def _peptide_separations(molecular_system, max_separation):
    groups, links = _peptide_group_links(molecular_system, "spring")
    neighbors = {}
    for first, second in links:
        neighbors.setdefault(first, set()).add(second)
        neighbors.setdefault(second, set()).add(first)
    local = {}
    for start in neighbors:
        reached = {start}
        frontier = {start}
        for distance in range(1, max_separation + 1):
            frontier = {
                node for current in frontier for node in neighbors[current]
            } - reached
            if not frontier:
                break
            reached.update(frontier)
            local.update(((start, end), distance) for end in frontier)
    return groups, local


@dataclass(frozen=True)
class EDENMSpring:
    """ED-ENM weights on assigned peptide paths and spatial contacts.

    A local separation S uses sequence_scale / S². Other eligible
    contacts use (reference_distance / distance)**exponent.
    """

    sequence_scale: float = 60.0
    max_separation: int = 3
    reference_distance: object = "6 angstroms"
    exponent: float = 6.0

    def _prepare(self, molecular_system):
        from ._private.arguments import integer

        separation = integer(self.max_separation, "max_separation", 1)
        amplitude = scalar(self.sequence_scale, "sequence_scale")
        distance = float(
            puw.get_value(
                length(self.reference_distance, "reference_distance"), to_unit="nm"
            )
        )
        exponent = scalar(self.exponent, "exponent")
        if amplitude <= 0 or distance <= 0 or exponent <= 0:
            invalid(
                "spring",
                "positive ED-ENM sequence scale, reference distance and exponent",
            )
        groups, local = _peptide_separations(molecular_system, separation)
        return _EDWeights(
            atom_groups=groups,
            parameters={
                "kind": "ed_enm",
                "sequence_scale": amplitude,
                "max_separation": separation,
                "reference_distance": {"value": distance, "unit": "nm"},
                "exponent": exponent,
            },
            methods=("ed_enm",),
            local_weights={pair: amplitude / path**2 for pair, path in local.items()},
            reference_distance_nm=distance,
            exponent=exponent,
        )


@dataclass(frozen=True, kw_only=True)
class _EDWeights(_TopologySpringWeights):
    local_weights: dict
    reference_distance_nm: float
    exponent: float

    def weights(self, distances, atom_pairs):
        local = np.asarray(
            [
                self.local_weights.get(tuple(pair), 0.0)
                for pair in self.atom_groups[atom_pairs]
            ]
        )
        mask = local == 0
        with np.errstate(over="ignore"):
            local[mask] = (
                self.reference_distance_nm / distances[mask]
            ) ** self.exponent
        return local


@dataclass(frozen=True)
class TypedRadiusSpring:
    """Uniform weights inside the strict sum of atom-name-specific radii."""

    radii: Mapping
    default_radius: object = "7.5 angstroms"
    scale: float = 1.0

    def _radii_nm(self):
        if not isinstance(self.radii, Mapping) or any(
            not isinstance(key, str) for key in self.radii
        ):
            invalid("radii", "a mapping of atom names to lengths")
        defaults = float(
            puw.get_value(length(self.default_radius, "default_radius"), to_unit="nm")
        )
        radii = {
            key: float(puw.get_value(length(value, "radii"), to_unit="nm"))
            for key, value in self.radii.items()
        }
        if defaults <= 0 or any(value <= 0 for value in radii.values()):
            invalid("radii", "positive atom radii")
        return radii, defaults

    @property
    def candidate_cutoff(self):
        """A sufficient global cutoff for all configured pair types."""
        radii, default = self._radii_nm()
        return puw.quantity(2 * max([default, *radii.values()]), "nm")

    def _prepare(self, molecular_system):
        import molsysmt as msm

        radii, default = self._radii_nm()
        scale = scalar(self.scale, "scale")
        if scale <= 0:
            invalid("scale", "a positive typed-radius spring scale")
        names = msm.get(molecular_system, element="atom", atom_name=True)
        categories = {name: index for index, name in enumerate(radii)}
        codes = (
            np.asarray([categories.get(name, -1) for name in names], dtype=int)
            if names is not None
            else np.full(msm.get(molecular_system, n_atoms=True), -1, dtype=int)
        )
        return _RadiusWeights(
            atom_groups=codes,
            parameters={
                "kind": "typed_radius",
                "radii": {"value": radii, "unit": "nm"},
                "default_radius": {"value": default, "unit": "nm"},
                "scale": scale,
            },
            methods=("typed_radius",),
            radii_nm=np.asarray([*radii.values(), default]),
            scale=scale,
        )


@dataclass(frozen=True, kw_only=True)
class _RadiusWeights(_TopologySpringWeights):
    radii_nm: np.ndarray
    scale: float

    def validate_cutoff(self, cutoff, atom_indices):
        if len(atom_indices) < 2 or isinstance(cutoff, str):
            return
        selected_radii = self.radii_nm[self.atom_groups[atom_indices]]
        required = np.partition(selected_radii, -2)[-2:].sum()
        if puw.get_value(cutoff, to_unit="nm") < required:
            invalid(
                "cutoff", f"at least {required:.8g} nm for the selected typed radii"
            )

    def weights(self, distances, atom_pairs):
        limits = self.radii_nm[self.atom_groups[atom_pairs]].sum(axis=1)
        return np.where(distances < limits, self.scale, 0.0)


_DSSP_CODES = frozenset(("H", "G", "I", "E", "B", "T", "S", " ", "NA"))


def _dssp_codes(values):
    labels = np.asarray(values, dtype=object)
    if labels.ndim != 1 or any(
        not isinstance(label, str) or label not in _DSSP_CODES for label in labels
    ):
        invalid("assignments", "full DSSP codes H, G, I, E, B, T, S, space or NA")
    return labels.astype("U2")


@dataclass(frozen=True, kw_only=True)
class SecondaryStructureSpring:
    """Weight protein Cα contacts by peptide connectivity and DSSP segments.

    Peptide neighbors take precedence at any distance inside the model cutoff.
    In a continuous helix, H/G/I contacts can span up to 4/3/5 peptide bonds
    at a distance up to helix_distance. E contacts spanning distinct strands
    can receive sheet_factor at a distance up to sheet_distance. Each factor
    multiplies base_scale. Other contacts, including any with a non-Cα
    endpoint, have weight base_scale.

    With assignments=None, MolSysMT assigns full DSSP codes on the entire
    chosen structure through its optional MDTraj provider. An explicit sequence
    contains one code per source group in MolSysMT group-index order. A
    mapping from group indices to codes may omit groups, which receive NA.
    NA leaves the peptide rule active and breaks helical or strand segments.
    """

    assignments: object = None
    base_scale: float = 1.0
    peptide_factor: float = 10.0
    helix_factor: float = 6.0
    sheet_factor: float = 6.0
    helix_distance: object = "7 angstrom"
    sheet_distance: object = "6 angstrom"

    def _prepare(self, molecular_system, atom_indices):
        import molsysmt as msm

        factors = {
            name: scalar(getattr(self, name), name)
            for name in ("base_scale", "peptide_factor", "helix_factor", "sheet_factor")
        }
        for name, value in factors.items():
            if value <= 0:
                invalid(name, "a positive dimensionless value")
        base = factors["base_scale"]
        scales = np.array(
            [
                base,
                base * factors["peptide_factor"],
                base * factors["helix_factor"],
                base * factors["sheet_factor"],
            ]
        )
        if not np.isfinite(scales).all() or np.any(scales <= 0):
            invalid("spring", "positive finite effective secondary-structure weights")

        distances = {}
        for name in ("helix_distance", "sheet_distance"):
            value = float(
                puw.get_value(length(getattr(self, name), name), to_unit="nm")
            )
            if value <= 0:
                invalid(name, "a positive length")
            distances[name] = value

        groups, links = _peptide_group_links(molecular_system, "spring")
        n_groups = int(msm.get(molecular_system, n_groups=True))
        protein_groups = np.asarray(
            msm.select(
                molecular_system,
                element="group",
                selection='group_type == "amino acid"',
            ),
            dtype=np.int64,
        )
        protein = np.zeros(n_groups, dtype=bool)
        protein[protein_groups] = True
        links = links[protein[links].all(axis=1)]
        calpha = np.asarray(
            msm.select(
                molecular_system,
                selection='atom_name == "CA" and group_type == "amino acid"',
            ),
            dtype=np.int64,
        )
        atom_groups = np.full(len(groups), -1, dtype=np.int64)
        atom_groups[calpha] = groups[calpha]
        selected_groups = atom_groups[atom_indices]
        selected_groups = selected_groups[selected_groups >= 0]
        if not len(selected_groups) or len(np.unique(selected_groups)) != len(
            selected_groups
        ):
            invalid(
                "selection", "protein Cα nodes with at most one Cα per selected group"
            )

        codes, source, methods = self._assign(
            molecular_system, protein_groups, n_groups
        )
        # Rust needs the structural class of each group. NA and DSSP's blank loop
        # remain distinct in the recorded assignments and neither forms a segment.
        labels = codes.astype("S2").view(np.uint8).reshape(n_groups, 2)[:, 0]
        parameters = {
            "kind": "secondary_structure",
            **factors,
            **{
                name: {"value": value, "unit": "nm"}
                for name, value in distances.items()
            },
            "assignment_source": source,
            "group_indices": protein_groups.tolist(),
            "dssp_codes": codes[protein_groups].tolist(),
        }
        return _SecondaryStructureWeights(
            atom_groups=atom_groups,
            labels=labels,
            links=links,
            scales=scales,
            helix_distance=distances["helix_distance"],
            sheet_distance=distances["sheet_distance"],
            parameters=parameters,
            methods=("sequence", "secondary_structure_background", *methods),
        )

    def _assign(self, molecular_system, protein_groups, n_groups):
        import molsysmt as msm

        assignments = self.assignments
        if assignments is None:
            assign = getattr(msm.structure, "get_secondary_structure", None)
            if not callable(assign):
                invalid(
                    "assignments",
                    "explicit group labels or MolSysMT with get_secondary_structure",
                )
            result = assign(
                molecular_system,
                selection=protein_groups,
                structure_indices=0,
                simplified=False,
                engine="MDTraj",
            )
            if np.shape(result) != (1, len(protein_groups)):
                invalid(
                    "assignments",
                    "one full DSSP code per protein group in the chosen structure",
                )
            codes = np.full(n_groups, "NA", dtype="U2")
            codes[protein_groups] = _dssp_codes(result[0])
            if np.all(codes[protein_groups] == "NA"):
                invalid(
                    "assignments",
                    "observed backbone DSSP codes or explicit group labels",
                )
            version = getattr(modules.get("mdtraj"), "__version__", None)
            source = {
                "kind": "dssp",
                "provider": "MolSysMT",
                "provider_version": msm.__version__,
                "engine": "MDTraj",
                "engine_version": str(version) if version is not None else None,
            }
            methods = ("DSSP", "mdtraj")
            if version is not None:
                methods += (f"mdtraj:{version}",)
            return codes, source, methods

        if isinstance(assignments, Mapping):
            indices = list(assignments)
            if any(
                isinstance(i, (bool, np.bool_))
                or not isinstance(i, (int, np.integer))
                or i < 0
                or i >= n_groups
                for i in indices
            ):
                invalid("assignments", "MolSysMT group indices in the source topology")
            codes = np.full(n_groups, "NA", dtype="U2")
            codes[np.asarray(indices, dtype=np.int64)] = _dssp_codes(
                list(assignments.values())
            )
        else:
            codes = _dssp_codes(assignments)
            if len(codes) != n_groups:
                invalid("assignments", "one full DSSP code per source group")
        return codes, {"kind": "supplied"}, ()


@dataclass(frozen=True, kw_only=True)
class _SecondaryStructureWeights(_TopologySpringWeights):
    labels: np.ndarray
    links: np.ndarray
    scales: np.ndarray
    helix_distance: float
    sheet_distance: float

    def weights(self, distances, atom_pairs):
        from . import _rust

        try:
            classes = _rust.secondary_structure_contacts(
                self.labels,
                self.links,
                self.atom_groups[atom_pairs],
                np.asarray(distances, dtype=np.float64),
                self.helix_distance,
                self.sheet_distance,
            )
        except ValueError as error:
            raise ArgumentError(
                extra={
                    "argument": "spring",
                    "requirement": f"valid peptide paths ({error})",
                }
            ) from error
        return self.scales[classes]
