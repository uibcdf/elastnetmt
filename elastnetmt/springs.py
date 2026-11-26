"""Spring laws for Gaussian and anisotropic elastic networks."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from sys import modules

import numpy as np

from ._private.arguments import invalid, length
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
    if isinstance(spring, InversePowerSpring):
        weights = spring.weights(distances)
    elif isinstance(spring, SequenceSpring):
        weights = spring.weights(molecular_system, atom_pairs)
    elif isinstance(spring, _TopologySpringWeights):
        weights = spring.weights(distances, atom_pairs)
    elif callable(spring):
        weights = spring(puw.quantity(distances.copy(), "nm"), atom_pairs.copy())
        try:
            weights = np.asarray(weights, dtype=float)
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


def _peptide_group_links(molecular_system, argument):
    """Select directed peptide links from the bonds assigned by MolSysMT."""
    import molsysmt as msm

    data = msm.get(
        molecular_system,
        element="atom",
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
class _TopologySpringWeights:
    atom_groups: np.ndarray
    parameters: dict
    methods: tuple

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
        groups, links = _peptide_group_links(molecular_system, "spring")
        neighbors = {}
        for a, b in links:
            neighbors.setdefault(a, set()).add(b)
            neighbors.setdefault(b, set()).add(a)
        if not neighbors:
            invalid("spring", "at least one assigned inter-residue peptide bond")
        local = set()
        for start in neighbors:
            reached = {start}
            frontier = {start}
            for _ in range(separation):
                frontier = {
                    next_node
                    for current in frontier
                    for next_node in neighbors[current]
                } - reached
                if not frontier:
                    break
                reached.update(frontier)
            local.update((start, end) for end in reached if end != start)
        return _SequenceWeights(
            atom_groups=groups,
            parameters={
                "kind": "peptide_path",
                "short_range_factor": factor,
                "max_separation": separation,
                "base_scale": base,
            },
            methods=("sequence",),
            near_groups=local,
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
