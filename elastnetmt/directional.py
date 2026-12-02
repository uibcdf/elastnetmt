"""Directional elastic response on ordered source and receiver axes."""

from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._private.archive import NumericResultArchive, atom_axis, read_numeric_archive
from ._private.arguments import integer, invalid
from ._private.low_modes import LowModeSpectrum
from ._private.network_analysis import coordinates_axis, write_result_archive
from ._pyunitwizard import puw
from .model import AnisotropicNetworkModel

_RESPONSE_SCHEMA = "elastnetmt.directional_response@1"
_FIT_SCHEMA = "elastnetmt.directional_force_fit@1"
_AXES = ("source_atoms", "receiver_atoms")
_RESPONSE_FIELDS = (*_AXES, "forces", "norms", "displacements")
_FIT_FIELDS = (
    *_AXES,
    "forces",
    "overlap",
    "residual_rms_nm",
    "gain",
    "rank",
    "target_nm",
)
_FORCE_CONVENTION = "normalized spring units"


def _load(path, schema, fields):
    arrays, metadata = read_numeric_archive(path, schema, fields)
    for name in _AXES:
        atom_axis(arrays[name], np.iinfo(np.int64).max)
    if (
        metadata.get("force_convention") != _FORCE_CONVENTION
        or not isinstance(metadata.get("parameters"), dict)
        or not isinstance(metadata.get("attribution"), dict)
    ):
        invalid("path", "recorded directional response units and provenance")
    return arrays, metadata


@dataclass(frozen=True)
class DirectionalResponse:
    """Independent force trials on model nodes in normalized spring units.

    Forces have axes (source, trial, Cartesian). Norms have axes (source,
    trial, receiver). Optional signed displacements append a Cartesian axis.
    """

    source_atoms: np.ndarray
    receiver_atoms: np.ndarray
    forces: np.ndarray
    norms: np.ndarray
    displacements: np.ndarray | None
    parameters: dict
    attribution: dict

    def save(self, path):
        """Save numeric axes, results and original provenance."""
        arrays = {name: getattr(self, name) for name in _RESPONSE_FIELDS}
        if self.displacements is None:
            arrays["displacements"] = np.empty(0)
        write_result_archive(
            path,
            {
                "schema": _RESPONSE_SCHEMA,
                "force_convention": _FORCE_CONVENTION,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **arrays,
        )

    @classmethod
    def load(cls, path):
        """Reopen a directional scan without resolving its model."""
        arrays, metadata = _load(path, _RESPONSE_SCHEMA, _RESPONSE_FIELDS)
        forces, norms, vectors = (
            arrays["forces"],
            arrays["norms"],
            arrays["displacements"],
        )
        shape = (
            len(arrays["source_atoms"]),
            forces.shape[1] if forces.ndim == 3 else 0,
        )
        output_shape = (*shape, len(arrays["receiver_atoms"]))
        if (
            not all(
                a.dtype.kind == "f" and np.isfinite(a).all()
                for a in (forces, norms, vectors)
            )
            or not shape[1]
            or forces.shape != (*shape, 3)
            or norms.shape != output_shape
            or np.any(norms < 0)
            or vectors.shape not in ((0,), (*output_shape, 3))
        ):
            invalid("path", "directional responses on the recorded force axes")
        if vectors.shape == (0,):
            arrays["displacements"] = None
        return cls(
            **arrays,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )


@dataclass(frozen=True)
class DirectionalForceFit:
    """Minimum-norm force and attainable response per independently fitted site."""

    source_atoms: np.ndarray
    receiver_atoms: np.ndarray
    forces: np.ndarray
    overlap: np.ndarray
    residual_rms_nm: np.ndarray
    gain: np.ndarray
    rank: np.ndarray
    target_nm: np.ndarray
    parameters: dict
    attribution: dict

    @property
    def force_norm(self):
        """Magnitude of each force in the recorded normalized convention."""
        return np.hypot.reduce(self.forces, axis=1)

    @property
    def directions(self):
        """Signed unit directions, with NaN for zero fitted forces."""
        norm = self.force_norm[:, None]
        return np.divide(
            self.forces, norm, out=np.full_like(self.forces, np.nan), where=norm > 0
        )

    @property
    def residual_rms(self):
        """Residual displacement per receiver as a length quantity."""
        return puw.quantity(self.residual_rms_nm, "nm")

    def save(self, path):
        """Save the fit and its original model and alignment context."""
        write_result_archive(
            path,
            {
                "schema": _FIT_SCHEMA,
                "force_convention": _FORCE_CONVENTION,
                "length_unit": "nm",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _FIT_FIELDS},
        )

    @classmethod
    def load(cls, path):
        """Reopen a fit and validate its ordered axes and length unit."""
        arrays, metadata = _load(path, _FIT_SCHEMA, _FIT_FIELDS)
        n = len(arrays["source_atoms"])
        rank = arrays["rank"]
        if (
            metadata.get("length_unit") != "nm"
            or arrays["forces"].shape != (n, 3)
            or arrays["target_nm"].shape != (len(arrays["receiver_atoms"]), 3)
            or not all(
                arrays[name].dtype.kind == "f" and np.isfinite(arrays[name]).all()
                for name in _FIT_FIELDS
                if name not in (*_AXES, "rank")
            )
            or any(
                arrays[name].shape != (n,) or np.any(arrays[name] < 0)
                for name in ("overlap", "residual_rms_nm", "gain")
            )
            or np.any(arrays["overlap"] > 1)
            or rank.shape != (n,)
            or rank.dtype.kind not in "iu"
            or np.any((rank < 0) | (rank > 3))
        ):
            invalid("path", "finite directional fit values on the recorded atom axes")
        return cls(
            **arrays,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )


@dataclass(frozen=True)
class ContactForceFit(NumericResultArchive):
    """Independent one-dimensional fits for longitudinal contact force pairs."""

    source_atom_pairs: np.ndarray
    receiver_atoms: np.ndarray
    contact_directions: np.ndarray
    signed_forces: np.ndarray
    overlap: np.ndarray
    residual_rms_nm: np.ndarray
    gain: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.contact_force_fit@1"
    _units = {
        "force": _FORCE_CONVENTION,
        "residual_rms": "nm",
        "overlap": "dimensionless",
    }

    def _check_archive(self):
        atom_axis(self.receiver_atoms, np.iinfo(np.int64).max)
        pairs = self.source_atom_pairs
        if (
            pairs.ndim != 2
            or pairs.shape[1] != 2
            or not len(pairs)
            or pairs.dtype.kind not in "iu"
            or np.any(pairs < 0)
            or np.any(pairs[:, 0] == pairs[:, 1])
            or self.contact_directions.shape != (len(pairs), 3)
            or any(
                a.shape != (len(pairs),)
                for a in (
                    self.signed_forces,
                    self.overlap,
                    self.residual_rms_nm,
                    self.gain,
                )
            )
            or np.any((self.overlap < 0) | (self.overlap > 1))
            or np.any(self.gain < 0)
            or np.any(self.residual_rms_nm < 0)
        ):
            invalid("path", "contact force fits on the recorded atom and pair axes")


def _axes(model, sources, receivers):
    if (
        not isinstance(model, (AnisotropicNetworkModel, LowModeSpectrum))
        or model._components != 3
        or model._network.periodic
    ):
        invalid("model", "an isolated Cartesian ANM or its low-mode spectrum")
    return model._axis(sources, "sources"), model._axis(receivers, "receivers")


def _factors(model, receivers, n_modes):
    factors, total = model._spectral_factors(n_modes)
    mode_count = factors.shape[1]
    parameters = {
        "model": model._model_metadata(),
        "reference_structure_index": model._input_structure_index,
        "n_modes": mode_count,
        "total_modes": total,
    }
    return (
        factors.reshape(model.n_nodes, 3, mode_count),
        factors[coordinates_axis(receivers, 3)],
        parameters,
    )


def _response_blocks(factors, receiver_factors, sources, batch_size):
    from . import _rust

    # Keep the three Cartesian response columns per source below 4 MiB
    # whenever a single source fits in that budget.
    batch_size = min(batch_size, max(1, 160_000 // len(receiver_factors)))
    for start in range(0, len(sources), batch_size):
        chunk = sources[start : start + batch_size]
        blocks = _rust.covariance(
            factors[chunk].reshape(3 * len(chunk), -1), receiver_factors
        ).reshape(len(chunk), 3, -1)
        for offset, block in enumerate(blocks):
            yield start + offset, block


@signal(tags=["enm", "response", "directional"])
@arg_digest()
def directional_response(
    model,
    forces,
    *,
    sources=None,
    receivers=None,
    n_modes="all",
    include_vectors=False,
    batch_size=128,
    skip_digestion=False,
):
    """Apply each force trial to one site independently.

    Select nodes by model positions or MolSysMT expressions. Supply a common
    (trial, 3) table or a (source, trial, 3) table of normalized force vectors.
    The default returns norms at each receiver. Set include_vectors for
    signed Cartesian displacements. The batch size bounds trial work space.
    """
    source, receiver = _axes(model, sources, receivers)
    forces = np.asarray(forces)
    if forces.dtype.kind not in "iuf" or forces.shape[-1:] != (3,) or not forces.size:
        invalid("forces", "a nonempty table of finite Cartesian trial vectors")
    if forces.ndim == 2:
        forces = np.broadcast_to(forces, (len(source), *forces.shape))
    if forces.ndim != 3 or forces.shape[0] != len(source):
        invalid("forces", "a common trial table or one table per source")
    forces = np.array(forces, dtype=float)
    if not np.isfinite(forces).all():
        invalid("forces", "finite normalized Cartesian coefficients")
    factors, receiver_factors, parameters = _factors(model, receiver, n_modes)
    shape = (*forces.shape[:2], len(receiver))
    norms = np.empty(shape)
    displacements = np.empty((*shape, 3)) if include_vectors else None
    for position, block in _response_blocks(
        factors, receiver_factors, source, batch_size
    ):
        for start in range(0, shape[1], batch_size):
            trial = slice(start, start + batch_size)
            response = (forces[position, trial] @ block).reshape(-1, len(receiver), 3)
            if displacements is not None:
                displacements[position, trial] = response
            norms[position, trial] = np.hypot.reduce(response, axis=2)
    if not np.isfinite(norms).all():
        invalid("forces", "forces with finite directional responses")
    return DirectionalResponse(
        model.atom_indices[source],
        model.atom_indices[receiver],
        forces,
        norms,
        displacements,
        parameters,
        model._credit("directional_response", "PRS", "directional_prs"),
    )


def _aligned_target(
    model, target_system, structure_indices, atom_map, alignment_nodes, receivers
):
    if atom_map is None:
        invalid("atom_map", "an explicit reference-to-target atom map")
    alignment = model._axis(alignment_nodes, "alignment_nodes")
    fit_atoms = model.atom_indices[alignment]
    receiver_atoms = model.atom_indices[receivers]
    reference = np.union1d(fit_atoms, receiver_atoms)
    try:
        mapped = np.asarray(
            [integer(atom_map[int(atom)], "atom_map") for atom in reference]
        )
    except (KeyError, TypeError, IndexError):
        invalid("atom_map", "one mapped atom for every fitting and receiving atom")
    if len(np.unique(mapped)) != len(mapped):
        invalid("atom_map", "a one-to-one correspondence on the used atom axes")
    target = msm.convert(
        target_system,
        to_form="molsysmt.MolSys",
        structure_indices=structure_indices,
    )
    if np.any(mapped >= msm.get(target, n_atoms=True)):
        invalid("atom_map", "in-range target atom indices")
    target_fit = mapped[np.searchsorted(reference, fit_atoms)]
    target_receivers = mapped[np.searchsorted(reference, receiver_atoms)]
    fitted = msm.structure.least_rmsd_fit(
        target,
        selection_fit=target_fit,
        reference_molecular_system=model.molecular_system,
        reference_selection_fit=fit_atoms,
        precision="double",
    )
    return (
        fitted,
        target_receivers,
        {
            "reference_alignment_atoms": fit_atoms.tolist(),
            "target_alignment_atoms": target_fit.tolist(),
            "target_receiver_atoms": target_receivers.tolist(),
            "alignment": "MolSysMT least_rmsd_fit",
        },
    )


@signal(tags=["enm", "response", "inverse"])
@arg_digest()
def fit_directional_response(
    model,
    target_displacement=None,
    *,
    target_system=None,
    atom_map=None,
    alignment_nodes=None,
    target_structure_index=0,
    sources=None,
    receivers=None,
    n_modes="all",
    rank_tolerance=1e-12,
    skip_digestion=False,
):
    """Find each site's minimum-norm force matching a target displacement.

    Supply a length quantity in receiver order, or a target system and
    one-to-one atom map keyed by source-system atom indices. Alignment uses
    all model nodes by default and can use a separate fitting selection.
    The rank tolerance is relative to the largest response singular value.
    """
    source, receiver = _axes(model, sources, receivers)
    if not 0 < rank_tolerance < 1:
        invalid("rank_tolerance", "a relative cutoff between zero and one")
    if (target_displacement is None) == (target_system is None):
        invalid("target_displacement", "one mapped displacement or one target system")
    context = {"alignment": "supplied displacement"}
    if target_system is not None:
        aligned, mapped, context = _aligned_target(
            model,
            target_system,
            target_structure_index,
            atom_map,
            alignment_nodes,
            receiver,
        )
        xyz = puw.get_value(msm.get(aligned, coordinates=True), to_unit="nm")[0]
        target_displacement = xyz[mapped] - model._coordinates()[receiver]
        context["target_structure_index"] = target_structure_index
    displacement = np.asarray(target_displacement, dtype=float)
    if (
        displacement.shape != (len(receiver), 3)
        or not np.isfinite(displacement).all()
        or not np.any(displacement)
    ):
        invalid(
            "target_displacement",
            "a finite, nonzero Cartesian length vector per receiver",
        )
    factors, receiver_factors, parameters = _factors(model, receiver, n_modes)
    target = displacement.ravel()
    target_norm = np.hypot.reduce(target)
    if not np.isfinite(target_norm):
        invalid("target_displacement", "a finite target norm")
    if receiver_factors.shape[1] < receiver_factors.shape[0]:
        basis, receiver_factors = np.linalg.qr(receiver_factors, mode="reduced")
        rhs = basis.T @ target
        orthogonal = np.hypot.reduce(target - basis @ rhs)
    else:
        rhs, orthogonal = target, 0.0
    forces = np.empty((len(source), 3))
    overlap, residual, gain = np.empty((3, len(source)))
    ranks = np.empty(len(source), dtype=int)
    rhs = rhs / target_norm
    orthogonal /= target_norm
    for position, block in _response_blocks(factors, receiver_factors, source, 128):
        operator = block.T
        fitted, _, ranks[position], _ = np.linalg.lstsq(
            operator, rhs, rcond=rank_tolerance
        )
        attained = operator @ fitted
        attainable_norm = np.hypot.reduce(attained)
        force_norm = np.hypot.reduce(fitted)
        overlap[position] = min(1.0, attainable_norm)
        residual[position] = np.hypot(np.hypot.reduce(rhs - attained), orthogonal) * (
            target_norm / np.sqrt(len(receiver))
        )
        gain[position] = attainable_norm / force_norm if force_norm > 0 else 0.0
        forces[position] = fitted * target_norm
    if not all(
        np.isfinite(values).all() for values in (forces, overlap, residual, gain)
    ):
        invalid("target_displacement", "a fit within finite numerical range")
    return DirectionalForceFit(
        model.atom_indices[source],
        model.atom_indices[receiver],
        forces,
        overlap,
        residual,
        gain,
        ranks,
        displacement,
        {**parameters, **context, "rank_tolerance": rank_tolerance},
        model._credit(
            "fit_directional_response",
            "PRS",
            "directional_prs",
            *([f"molsysmt:{msm.__version__}"] if target_system is not None else []),
        ),
    )


@signal(tags=["enm", "response", "inverse"])
@arg_digest()
def fit_contact_forces(
    model,
    target_displacement,
    *,
    pairs=None,
    receivers=None,
    n_modes="all",
    batch_size=128,
    skip_digestion=False,
):
    """Fit one equal-and-opposite force pair per selected ANM contact.

    Pair endpoints index the model node axis. Positive coefficients pull
    endpoints apart, and negative coefficients push them together. The target
    is a nonzero length vector on the receiver axis. By default test every
    active spring contact between retained nodes. A relaxed subsystem uses
    its local node order and the original physical springs on that axis.
    Zero-response pairs have zero inferred force.
    """
    from . import _rust

    _, receiver = _axes(model, None, receivers)
    active = model._network.edges
    pairs = active if pairs is None else np.asarray(pairs)
    if (
        pairs.ndim != 2
        or pairs.shape[1] != 2
        or not len(pairs)
        or pairs.dtype.kind not in "iu"
        or np.any(pairs < 0)
        or np.any(pairs >= model.n_nodes)
    ):
        invalid("pairs", "nonempty two-column model contact positions")
    keys = {tuple(pair) for pair in np.sort(active, axis=1)}
    if any(tuple(pair) not in keys for pair in np.sort(pairs, axis=1)):
        invalid("pairs", "active contacts of the source model")
    target = np.asarray(target_displacement, dtype=float)
    if target.shape != (len(receiver), 3) or not np.isfinite(target).all():
        invalid("target_displacement", "a finite Cartesian length vector per receiver")
    target_norm = np.hypot.reduce(target.ravel())
    if not np.isfinite(target_norm) or not target_norm:
        invalid("target_displacement", "a finite nonzero displacement norm")
    unit_target = target.ravel() / target_norm
    factors, receiver_factors, parameters = _factors(model, receiver, n_modes)
    left, right = pairs.T
    directions = model._coordinates()[right] - model._coordinates()[left]
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    strength, overlap, residual, gain = np.empty((4, len(pairs)))
    for start in range(0, len(pairs), batch_size):
        chunk = slice(start, start + batch_size)
        modal_factors = np.einsum(
            "pa,pam->pm",
            directions[chunk],
            factors[right[chunk]] - factors[left[chunk]],
        )
        response = _rust.covariance(modal_factors, receiver_factors)
        norm = np.hypot.reduce(response, axis=1)
        unit_response = np.divide(
            response,
            norm[:, None],
            out=np.zeros_like(response),
            where=norm[:, None] > 0,
        )
        projection = unit_response @ unit_target
        strength[chunk] = np.divide(
            projection * target_norm, norm, out=np.zeros_like(norm), where=norm > 0
        )
        overlap[chunk] = np.minimum(1.0, np.abs(projection))
        delta = unit_target - projection[:, None] * unit_response
        residual[chunk] = np.hypot.reduce(delta, axis=1) * (
            target_norm / np.sqrt(len(receiver))
        )
        gain[chunk] = norm
    if not all(
        np.isfinite(values).all() for values in (strength, gain, residual, overlap)
    ):
        invalid("target_displacement", "contact fits within finite numerical range")
    return ContactForceFit(
        model.atom_indices[pairs],
        model.atom_indices[receiver],
        directions,
        strength,
        overlap,
        residual,
        gain,
        parameters,
        model._credit("fit_contact_forces", "PRS", "directional_prs"),
    )
