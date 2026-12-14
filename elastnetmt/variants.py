"""Elastic network variants with explicit local constraints and rigid blocks."""

from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.arguments import invalid, mechanical_quantity
from ._private.engines import diagonalize_rust
from ._private.network_analysis import ReducedNetwork
from ._private.smonitor import InvalidSpectrumError
from ._private.spectral import validate_spectrum
from ._pyunitwizard import puw
from .model import AnisotropicNetworkModel
from .springs import TypedRadiusSpring, _peptide_group_links, scalar

_TERM_TYPES = {
    "distance": (0, 2),
    "angle": (1, 3),
    "torsion": (2, 4),
    "curvature": (3, 3),
}
_RATIO_UNITS = {
    "distance": "dimensionless",
    "angle": "nm**2/rad**2",
    "torsion": "nm**2/rad**2",
    "curvature": "nm**4",
}


@dataclass(frozen=True)
class HarmonicTerm:
    """Restrain an internal coordinate about the observed reference.

    nodes are ordered model node positions. Weight multiplies the square of
    the coordinate displacement in the model's normalized energy. Distances
    use nm, angles and torsions use radians, and curvature uses inverse nm.
    For physical frequencies and thermal covariance, give the ratio of each
    internal force constant to the central spring stiffness. Use squared length
    per squared radian for angles and torsions, and length to the fourth power
    for curvature. Bare distance weights are dimensionless. Bare weights for
    the other kinds retain the normalized-model convention.
    Set ``backbone=True`` to require a directed path of assigned peptide
    bonds from N to C across consecutive selected groups.
    """

    kind: str
    nodes: tuple[int, ...]
    weight: object = 1.0
    backbone: bool = False

    @property
    def ratio_unit(self):
        if self.kind == "distance" or puw.is_quantity(self.weight):
            return _RATIO_UNITS[self.kind]
        return None


class GeneralizedAnisotropicNetworkModel(AnisotropicNetworkModel):
    """Combine central springs with harmonic internal-coordinate terms.

    Angle, torsion and curvature terms are confined to one chain when chain
    identities are available. Terms declared with ``backbone=True`` also
    follow peptide links within each connected segment.
    The Hessian uses exact derivatives at the reference conformation. A
    linear angle restrains bends in both transverse directions. Torsion
    requires two defined bond planes.
    """

    def __init__(self, molecular_system, *, terms, **options):
        options.setdefault("pbc", False)
        if options["pbc"]:
            invalid("pbc", "False for unwrapped internal-coordinate models")
        self.terms = tuple(terms)
        super().__init__(molecular_system, **options)
        self._internal_terms()
        self._term_atom_indices = self.atom_indices.copy()

    def _set_contacts(self, prepared):
        if hasattr(self, "_term_atom_indices") and not np.array_equal(
            prepared.atom_indices, self._term_atom_indices
        ):
            invalid(
                "selection", "the original mapped node axis for these harmonic terms"
            )
        super()._set_contacts(prepared)

    def _internal_terms(self):
        chains = msm.get(
            self.molecular_system,
            element="atom",
            selection=self.atom_indices,
            chain_index=True,
        )
        peptide_links = None
        result = []
        for term in self.terms:
            if not isinstance(term, HarmonicTerm) or term.kind not in _TERM_TYPES:
                invalid("terms", "HarmonicTerm entries with a known coordinate kind")
            kind, length = _TERM_TYPES[term.kind]
            axis = self._axis(term.nodes, "terms")
            if len(axis) != length:
                invalid(
                    "terms", f"{length} distinct positions for each {term.kind} term"
                )
            if (
                kind != 0
                and chains is not None
                and len(set(np.asarray(chains)[axis])) != 1
            ):
                invalid("terms", "one chain for each angle, torsion or curvature term")
            if type(term.backbone) is not bool:
                invalid("terms", "a boolean backbone flag on each harmonic term")
            if term.backbone:
                if peptide_links is None:
                    groups, links = _peptide_group_links(self.molecular_system, "terms")
                    node_groups = groups[self.atom_indices]
                    peptide_links = set(map(tuple, links.tolist()))
                path = node_groups[axis]
                if any(pair not in peptide_links for pair in zip(path[:-1], path[1:])):
                    invalid(
                        "terms",
                        "a backbone term along consecutive assigned N-to-C peptide links",
                    )
            weight = (
                mechanical_quantity(term.weight, "weight", _RATIO_UNITS[term.kind])
                if puw.is_quantity(term.weight)
                else scalar(term.weight, "weight")
            )
            if weight <= 0:
                invalid("terms", "positive harmonic weights")
            result.append((kind, axis.tolist(), weight))
        return result

    def _method_has_normalized_internal_terms(self):
        return any(term.ratio_unit is None for term in self.terms)

    def _augment_operator(self, matrix):
        from . import _rust

        try:
            return _rust.add_internal_terms(
                matrix, self._coordinates(), self._internal_terms()
            )
        except ValueError as exc:
            raise InvalidSpectrumError(
                extra={"model": "generalized ANM", "reason": str(exc)}
            ) from exc

    def _citations(self):
        methods = super()._citations()
        if self.terms:
            methods.append("generalized")
        if any(term.kind in ("angle", "torsion") for term in self.terms):
            methods.append("tensorial")
        if any(term.backbone for term in self.terms):
            methods.append(f"molsysmt:{msm.__version__}")
        return methods

    def _model_metadata(self):
        metadata = super()._model_metadata()
        metadata["internal_terms"] = [
            {
                "kind": term.kind,
                "node_indices": nodes,
                "weight": weight,
                "weight_unit": term.ratio_unit,
                **({"backbone": True} if term.backbone else {}),
            }
            for term, (_, nodes, weight) in zip(
                self.terms, self._internal_terms(), strict=True
            )
        ]
        return metadata


class TensorialNetworkModel(AnisotropicNetworkModel):
    """Stretch, contact-angle bending and backbone twist on selected Cα nodes.

    Set ``bending_ratio`` and ``twist_ratio`` to B/γ and K/γ with explicit
    squared-length units. Each pair of contacts sharing a center contributes
    one bending term. Twist follows assigned C–N peptide links exposed by
    MolSysMT and requires all four Cα nodes in the selection. A zero ratio
    disables its term. The model uses isolated, unwrapped coordinates and
    a uniform stretch spring.
    """

    @arg_digest()
    def __init__(
        self,
        molecular_system,
        *,
        bending_ratio,
        twist_ratio,
        selection='atom_name == "CA" and group_type == "amino acid"',
        structure_index=0,
        cutoff="8 angstroms",
        engine="auto",
        syntax="MolSysMT",
        pbc=False,
        spring=1.0,
        skip_digestion=False,
    ):
        if pbc:
            invalid("pbc", "False for a tensorial model on unwrapped coordinates")
        self._bending_ratio = bending_ratio
        self._twist_ratio = twist_ratio
        super().__init__(
            molecular_system,
            selection=selection,
            structure_index=structure_index,
            cutoff=cutoff,
            syntax=syntax,
            engine=engine,
            pbc=pbc,
            spring=spring,
            skip_digestion=True,
        )

    @property
    def bending_ratio(self):
        """The ratio B/γ with squared-length units."""
        return puw.quantity(self._bending_ratio, "nm**2")

    @property
    def twist_ratio(self):
        """The ratio K/γ with squared-length units."""
        return puw.quantity(self._twist_ratio, "nm**2")

    @property
    def n_bending_terms(self):
        """The number of active contact-angle terms."""
        return self._n_bending_terms

    @property
    def twist_quartets(self):
        """The ordered Cα positions of active twist terms on the model axis."""
        return self._twist_quartets.copy()

    def _backbone_quartets(self, groups):
        _, peptide = _peptide_group_links(self.molecular_system, "twist_ratio")
        if not len(peptide):
            invalid("twist_ratio", "a source with assigned inter-residue peptide bonds")
        nodes = {group: node for node, group in enumerate(groups)}
        following = {}
        preceding = set()
        for source, target in peptide:
            i, j = nodes.get(source), nodes.get(target)
            if i is None or j is None:
                continue
            if i in following or j in preceding:
                invalid(
                    "twist_ratio", "unambiguous peptide paths on the selected nodes"
                )
            following[i] = j
            preceding.add(j)
        quartets = []
        for i in range(len(groups)):
            path = [i]
            for _ in range(3):
                j = following.get(path[-1])
                if j is None or j in path:
                    break
                path.append(j)
            if len(path) == 4:
                quartets.append(path)
        return np.asarray(quartets, dtype=np.int64).reshape(-1, 4)

    def _set_contacts(self, prepared):
        if prepared.periodic:
            invalid("pbc", "False for a tensorial model on unwrapped coordinates")
        topology = msm.get(
            self.molecular_system,
            element="atom",
            selection=prepared.atom_indices,
            atom_name=True,
            group_index=True,
            output_type="dictionary",
        )
        groups = topology["group_index"]
        if (
            np.any(np.asarray(topology["atom_name"]) != "CA")
            or groups is None
            or None in groups
            or len(set(groups)) != len(prepared.atom_indices)
        ):
            invalid("selection", "one Cα node per selected residue")
        spring = scalar(self.spring, "spring")
        if spring <= 0:
            invalid("spring", "a positive uniform stretch weight")
        bending = spring * self._bending_ratio
        twist = spring * self._twist_ratio
        for name, ratio, weight in (
            ("bending_ratio", self._bending_ratio, bending),
            ("twist_ratio", self._twist_ratio, twist),
        ):
            if ratio and (weight <= 0 or not np.isfinite(weight)):
                invalid(name, "a ratio yielding a finite positive elastic weight")
        quartets = (
            self._backbone_quartets(groups)
            if twist
            else np.empty((0, 4), dtype=np.int64)
        )
        super()._set_contacts(prepared)
        self._bending_weight, self._twist_weight = bending, twist
        self._twist_quartets = quartets
        self._n_bending_terms = 0
        if bending:
            degrees = np.bincount(prepared.edges.ravel(), minlength=self.n_nodes)
            self._n_bending_terms = int(np.sum(degrees * (degrees - 1) // 2))

    def _augment_operator(self, matrix):
        from . import _rust

        if not self._n_bending_terms and not len(self._twist_quartets):
            return matrix
        try:
            return _rust.add_tensorial_terms(
                matrix,
                self._coordinates(),
                self._network.edges,
                self._twist_quartets,
                self._bending_weight,
                self._twist_weight,
            )
        except ValueError as exc:
            raise InvalidSpectrumError(
                extra={"model": "tensorial ENM", "reason": str(exc)}
            ) from exc

    def _citations(self):
        methods = super()._citations()
        if self._bending_ratio or self._twist_ratio:
            methods.append("tensorial")
        return methods

    def _model_metadata(self):
        metadata = super()._model_metadata()
        metadata["tensorial"] = {
            "bending_ratio": {"value": self._bending_ratio, "unit": "nm**2"},
            "twist_ratio": {"value": self._twist_ratio, "unit": "nm**2"},
            "n_bending_terms": self.n_bending_terms,
            "twist_quartets": self._twist_quartets.tolist(),
        }
        return metadata


class BlockNetwork(ReducedNetwork):
    """An ANM with rigid-body block modes lifted onto the reference atoms."""

    def __init__(self, model, operator, basis, blocks, *, block_axes=()):
        self.basis = basis
        self.basis.flags.writeable = False
        self.blocks = blocks
        self._block_axes = tuple(axis.copy() for axis in block_axes)
        for axis in self._block_axes:
            axis.flags.writeable = False
        super().__init__(model, np.arange(model.n_nodes), operator, method="RTB")

    def _solve(self):
        if self._eigenvalues is not None:
            return
        values, vectors = diagonalize_rust(self.operator)
        values, vectors = validate_spectrum(
            values,
            vectors,
            expected_zero_modes=0,
            model="RTB",
            allow_extra_zero_modes=True,
            allow_empty=True,
        )
        self._eigenvectors = self.basis @ vectors
        self._eigenvalues = values

    def get_force_constant_matrix(self):
        """Return the operator in the orthonormal rigid-body basis."""
        return super().get_force_constant_matrix()

    def _model_metadata(self):
        metadata = super()._model_metadata()
        if self._block_axes:
            metadata["rigid_blocks"] = [axis.tolist() for axis in self._block_axes]
        return metadata

    def reduce(self, nodes, **options):
        invalid(
            "model",
            "a Cartesian ANM for relaxation; reduce the original network before projecting",
        )


@signal(tags=["enm", "blocks"])
@arg_digest()
def rigid_blocks(model, blocks):
    """Project an isolated ANM onto translations and rotations of rigid blocks.

    blocks maps labels to disjoint node selections that partition the entire
    network. The geometric basis automatically retains only independent
    motions for single-point, collinear and general blocks.
    """
    from . import _rust

    if (
        not isinstance(model, AnisotropicNetworkModel)
        or model._network.periodic
        or not isinstance(blocks, Mapping)
        or not blocks
    ):
        invalid(
            "model/blocks", "an isolated ANM and a complete mapping of rigid blocks"
        )
    axes = {name: model._axis(nodes, "blocks") for name, nodes in blocks.items()}
    flattened = np.concatenate(tuple(axes.values()))
    if not np.array_equal(np.sort(flattened), np.arange(model.n_nodes)):
        invalid("blocks", "a disjoint partition of all model nodes")
    local_bases = []
    coordinates = model._coordinates()
    for axis in axes.values():
        points = coordinates[axis] - coordinates[axis].mean(axis=0)
        translation = np.broadcast_to(np.eye(3), (len(axis), 3, 3))
        rotation = np.cross(np.eye(3)[None, :, :], points[:, None, :]).transpose(
            0, 2, 1
        )
        scale = np.max(np.linalg.norm(points, axis=1))
        if scale > 0:
            rotation /= scale
        local, singular, _ = np.linalg.svd(
            np.concatenate((translation, rotation), axis=2).reshape(-1, 6),
            full_matrices=False,
        )
        tolerance = max(local.shape) * np.finfo(float).eps * singular[0]
        local_bases.append(local[:, singular > tolerance])
    width = sum(local.shape[1] for local in local_bases)
    basis = np.zeros((model.n_nodes, 3, width))
    offset = 0
    for axis, local in zip(axes.values(), local_bases, strict=True):
        end = offset + local.shape[1]
        basis[axis, :, offset:end] = local.reshape(len(axis), 3, -1)
        offset = end
    basis = basis.reshape(3 * model.n_nodes, width)
    operator = _rust.project(model.get_force_constant_matrix(), basis)
    return BlockNetwork(model, operator, basis, tuple(axes), block_axes=axes.values())


class ImplicitMembraneANM(AnisotropicNetworkModel):
    """Reinforce in-plane spring components within an oriented membrane slab.

    The slab is specified by its lower and upper distances along a unit
    normal. For each endpoint inside the slab, multiply in-plane components
    of the spring direction by scale**(1/4), leaving the normal unchanged.
    An entirely immersed, in-plane spring therefore gets weight scale.
    """

    def __init__(
        self, molecular_system, *, slab, normal=(0, 0, 1), scale=16.0, **options
    ):
        from ._pyunitwizard import puw

        options.setdefault("pbc", False)
        if options["pbc"]:
            invalid("pbc", "False for an oriented membrane slab")
        bounds = puw.ensure_quantity(slab, dimensionality={"[L]": 1})
        bounds = np.asarray(puw.get_value(bounds, to_unit="nm"))
        if (
            bounds.shape != (2,)
            or not np.isfinite(bounds).all()
            or bounds[0] >= bounds[1]
        ):
            invalid("slab", "two increasing lengths along the normal")
        vector = np.asarray(normal, dtype=float)
        if (
            vector.shape != (3,)
            or not np.isfinite(vector).all()
            or np.linalg.norm(vector) <= 0
        ):
            invalid("normal", "a finite nonzero three-dimensional direction")
        self._normal_input = vector.copy()
        self.normal = vector / np.linalg.norm(vector)
        self.scale = scalar(scale, "scale")
        if self.scale <= 0:
            invalid("scale", "a positive in-plane factor")
        self.slab = tuple(bounds)
        self._fixed_orientation = self.scale != 1.0
        super().__init__(molecular_system, **options)

    def _assemble_operator(self, engine_to_use):
        from ._private.engines import build_edge_operator

        edges = self._network.edges
        i, j = edges.T
        coordinates = self._coordinates()
        position = coordinates @ self.normal
        inside = (self.slab[0] < position) & (position < self.slab[1])
        exponent = (inside[i].astype(float) + inside[j]) * 0.25
        differences = coordinates[j] - coordinates[i]
        along_normal = (differences @ self.normal)[:, None] * self.normal
        scaled = (
            along_normal
            + (differences - along_normal) * self.scale ** exponent[:, None]
        )
        ratio = np.einsum("ij,ij->i", scaled, scaled) / self._network.distances**2
        return build_edge_operator(
            self.n_nodes, edges, scaled, self._weights * ratio, 3, engine=engine_to_use
        )

    def _citations(self):
        return [*super()._citations(), "membrane"]

    def _model_metadata(self):
        metadata = super()._model_metadata()
        metadata["membrane"] = {
            "slab": {"value": list(self.slab), "unit": "nm"},
            "normal": self.normal.tolist(),
            "scale": self.scale,
        }
        return metadata


def _anm_reassembly_options(model):
    """Detach the constructor inputs that define a supported ANM variant."""
    if type(model) is GeneralizedAnisotropicNetworkModel:
        return {"engine": model.engine, "terms": deepcopy(model.terms)}
    if type(model) is TensorialNetworkModel:
        return {
            "engine": model.engine,
            "bending_ratio": model.bending_ratio,
            "twist_ratio": model.twist_ratio,
        }
    if type(model) is ImplicitMembraneANM:
        return {
            "engine": model.engine,
            "slab": puw.quantity(model.slab, "nm"),
            "normal": model._normal_input.copy(),
            "scale": model.scale,
        }
    return {}


def _environment_source_atoms(model):
    from .model import GaussianNetworkModel

    if (
        type(model) not in (AnisotropicNetworkModel, GaussianNetworkModel)
        or model._network.periodic
        or callable(model._network.spring)
    ):
        invalid("model", "an isolated GNM or ANM with a built-in spring law")
    return np.sort(model.atom_indices)


@signal(tags=["enm", "environment"])
@arg_digest()
def explicit_environment(
    model,
    environment,
    *,
    environment_selection="all",
    masses=None,
    retain_environment=False,
    environment_motion="relaxed",
    skip_digestion=False,
):
    """Incorporate explicit environment nodes and return the retained model axis.

    Supply an oriented, prepared membrane or other environment in the common
    structure. Build contacts together using the model's existing cutoff. Peptide
    and secondary-structure spring laws retain the source topology and give
    every environment contact the base weight. The default lets the
    environment relax. Use ``environment_motion="fixed"`` to keep its nodes
    stationary while including their contacts. Result atom indices address
    the merged molecular system, with model atoms first. Set
    ``retain_environment=True`` to recover the explicit environment when
    sampling the reduced Cartesian model.
    """
    source_atoms = _environment_source_atoms(model)
    joined = msm.merge(
        [model.molecular_system, environment],
        selections=[source_atoms, environment_selection],
        structure_indices=[0, 0],
        to_form="molsysmt.MolSys",
    )
    result = _reduce_environment(
        model, joined, source_atoms, masses, retain_environment, environment_motion
    )
    result._credit("explicit_environment")
    return result


def _reduce_environment(
    model, joined, source_atoms, masses, retain_environment, environment_motion
):
    extra_atoms = msm.get(joined, n_atoms=True) - model.n_nodes
    if extra_atoms <= 0:
        invalid("environment_selection", "one or more explicit environment nodes")
    spring = model._network.spring
    context = model._network.spring_context
    if context is not None and not isinstance(spring, TypedRadiusSpring):
        spring = context.on_atom_axis(
            source_atoms, model._input_structure_index, extra_atoms=extra_atoms
        )
    combined = type(model)(
        joined, selection="all", pbc=False, cutoff=model.cutoff, spring=spring
    )
    retained = np.searchsorted(source_atoms, model.atom_indices)
    return combined.reduce(
        retained,
        masses=masses,
        retain_environment=retain_environment,
        environment_motion=environment_motion,
    )


@signal(tags=["enm", "environment"])
@arg_digest()
def crystal_environment(
    model,
    *,
    lattice_shell=1,
    environment_motion="fixed",
    retain_environment=False,
    masses=None,
    skip_digestion=False,
):
    """Couple an isolated GNM or ANM to contacting copies of its selected atoms.

    Build the model from a local PDB or MolSysMT PDBFileHandler with a unit
    cell and explicit symmetry operators. MolSysMT searches integer shifts
    from ``-lattice_shell`` to ``lattice_shell`` on each axis at the model
    cutoff. Check shell convergence for the particular structure and cutoff.
    Only contacting nodes enter this finite environment. By default they
    remain fixed. With ``environment_motion="relaxed"`` they relax independently.

    The reduced model's ``crystal`` dictionary maps each copy's original
    ``source_atom_indices`` to its merged ``environment_atom_indices``.
    As in ``explicit_environment``, masses follow the entire merged axis.
    """
    source_atoms = _environment_source_atoms(model)
    if isinstance(model.cutoff, str):
        invalid("model", "a finite cutoff for the crystal environment")
    neighbors = getattr(msm.pbc, "get_crystal_neighbors", None)
    if neighbors is None:
        invalid("model", "a MolSysMT version providing get_crystal_neighbors")
    source = model._input_molecular_system
    if msm.get_form(source) not in ("file:pdb", "molsysmt.PDBFileHandler"):
        invalid("model", "a model built from a PDB source with crystal symmetry")
    index = model._input_structure_index
    original = msm.get(
        source, selection=model.atom_indices, structure_indices=index, coordinates=True
    )
    current = msm.get(
        model.molecular_system, selection=model.atom_indices, coordinates=True
    )
    for coordinates in (original, current):
        if not np.array_equal(
            puw.get_value(coordinates, to_unit="nm")[0], model._coordinates()
        ):
            invalid("model", "unchanged node coordinates in the original PDB axes")
    records = neighbors(
        source,
        model.cutoff,
        selection=source_atoms,
        structure_indices=index,
        lattice_shell=lattice_shell,
        include_identity=False,
    )
    if not records:
        invalid("lattice_shell", "at least one crystal contact within the model cutoff")

    merged = msm.merge(
        [model.molecular_system] * (1 + len(records)),
        selections=[source_atoms, *(record["atom_indices"] for record in records)],
        to_form="molsysmt.MolSys",
        return_report=True,
    )
    joined = merged["molecular_system"]
    copies = []
    for record, occurrence in zip(
        records, merged["report"]["occurrences"][1:], strict=True
    ):
        source_indices, destination = np.asarray(occurrence["atom_correspondence"]).T
        if not np.array_equal(source_indices, record["atom_indices"]):
            invalid(
                "model", "crystal copy coordinates aligned to the merged atom order"
            )
        msm.set(joined, selection=destination, coordinates=record["coordinates"][None])
        copies.append(
            {
                "operation_id": record["operation_id"],
                "lattice_shift": list(record["lattice_shift"]),
                "source_atom_indices": source_indices.tolist(),
                "environment_atom_indices": destination.tolist(),
            }
        )
    result = _reduce_environment(
        model, joined, source_atoms, masses, retain_environment, environment_motion
    )
    result.crystal = {
        "structure_index": index,
        "lattice_shell": lattice_shell,
        "source_atom_indices": model.atom_indices.tolist(),
        "copies": copies,
    }
    result._source_methods = (*result._source_methods, f"molsysmt:{msm.__version__}")
    result._credit("crystal_environment")
    return result
