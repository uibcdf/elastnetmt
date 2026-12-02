"""Map scoring for mode-generated structures in an explicit Cartesian grid."""

from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from scipy.ndimage import gaussian_filter
from smonitor import signal

from ._ackredit import record
from ._private.archive import read_numeric_archive
from ._private.arguments import QuantityArgumentError, invalid
from ._private.network_analysis import coordinate_digest, write_result_archive
from ._pyunitwizard import puw
from .springs import scalar


def _lengths(quantity, name, shape, positive=False):
    try:
        values = np.asarray(
            puw.get_value(
                puw.ensure_quantity(quantity, standardized=False), to_unit="nm"
            )
        )
    except (QuantityArgumentError, TypeError, ValueError):
        invalid(name, "a length quantity in convertible units")
    if (
        values.shape != shape
        or values.dtype.kind not in "iuf"
        or not np.isfinite(values).all()
        or (positive and np.any(values <= 0))
    ):
        invalid(
            name, f"finite {'positive ' if positive else ''}lengths in shape {shape}"
        )
    return values.astype(float)


@dataclass(frozen=True, init=False)
class DensityMap:
    """Finite density on an orthogonal Cartesian XYZ grid with a boolean mask."""

    data: np.ndarray
    mask: np.ndarray
    spacing_nm: np.ndarray
    origin_nm: np.ndarray
    resolution_nm: float
    provenance: dict

    def __init__(
        self,
        data,
        *,
        spacing,
        origin,
        resolution,
        axis_order="xyz",
        mask=None,
        provenance=None,
    ):
        """Set grid axes, voxel-center origin and Gaussian FWHM as lengths."""
        if not isinstance(axis_order, str) or sorted(axis_order) != ["x", "y", "z"]:
            invalid("axis_order", "a permutation of xyz describing the input array")
        data = np.asarray(data)
        if (
            data.ndim != 3
            or any(length < 2 for length in data.shape)
            or data.dtype.kind not in "iuf"
            or not np.isfinite(data).all()
        ):
            invalid("data", "a finite real three-dimensional density grid")
        keep = np.ones(data.shape, dtype=bool) if mask is None else np.asarray(mask)
        if (
            keep.shape != data.shape
            or keep.dtype.kind != "b"
            or np.count_nonzero(keep) < 2
        ):
            invalid("mask", "a boolean mask selecting at least two voxels")
        order = tuple(axis_order.index(axis) for axis in "xyz")
        data = np.array(data.transpose(order), dtype=float, order="C")
        keep = np.array(keep.transpose(order), dtype=bool, order="C")
        if np.ptp(data[keep]) == 0:
            invalid("data", "nonconstant experimental density within the mask")
        arrays = {
            "data": data,
            "mask": keep,
            "spacing_nm": _lengths(spacing, "spacing", (3,), positive=True),
            "origin_nm": _lengths(origin, "origin", (3,)),
        }
        for name, values in arrays.items():
            values.flags.writeable = False
            object.__setattr__(self, name, values)
        object.__setattr__(
            self,
            "resolution_nm",
            float(_lengths(resolution, "resolution", (), positive=True)),
        )
        object.__setattr__(self, "provenance", dict(provenance or {}))

    @property
    def parameters(self):
        """Describe the map, the mask, and the exact scoring convention."""
        return {
            "shape_xyz": list(self.data.shape),
            "spacing": {"value": self.spacing_nm.tolist(), "unit": "nm"},
            "origin": {"value": self.origin_nm.tolist(), "unit": "nm"},
            "gaussian_fwhm": {"value": self.resolution_nm, "unit": "nm"},
            "map_sha256": coordinate_digest(self.data),
            "mask_sha256": sha256(self.mask.tobytes()).hexdigest(),
            "mask_voxels": int(self.mask.sum()),
            "score_method": "masked Pearson correlation",
            "rendering": "equal-weight selected atoms, trilinear deposition, Gaussian blur",
            **self.provenance,
        }

    def _citations(self):
        return [
            "clustrtb_reference",
            f"scipy:{version('scipy')}",
            *(
                [f"mrcfile:{self.provenance['reader_version']}"]
                if self.provenance.get("reader") == "mrcfile"
                else []
            ),
        ]

    def _score(self, coordinates_nm):
        coordinates = (coordinates_nm - self.origin_nm) / self.spacing_nm
        shape = np.asarray(self.data.shape)
        # Discard only atoms whose complete trilinear stencil lies outside.
        relevant = np.all((coordinates > -1) & (coordinates < shape), axis=1)
        coordinates = coordinates[relevant]
        if not len(coordinates):
            return np.nan
        lower = np.floor(coordinates).astype(np.int64)
        fraction = coordinates - lower
        deposited = np.zeros(self.data.shape)
        for corner in np.ndindex(2, 2, 2):
            index = lower + corner
            inside = np.all((index >= 0) & (index < shape), axis=1)
            mass = np.prod(np.where(corner, fraction, 1 - fraction), axis=1)
            np.add.at(deposited, tuple(index[inside].T), mass[inside])
        sigma = self.resolution_nm / np.sqrt(8 * np.log(2)) / self.spacing_nm
        simulated = gaussian_filter(deposited, sigma=sigma, mode="constant")[self.mask]
        observed = self.data[self.mask]
        simulated -= simulated.mean()
        observed -= observed.mean()
        scale = np.linalg.norm(simulated) * np.linalg.norm(observed)
        return (
            float(np.clip(simulated @ observed / scale, -1, 1)) if scale > 0 else np.nan
        )


@arg_digest()
@dep_digest("mrcfile")
def read_density_map(path, *, resolution, mask=None, origin_mode="header"):
    """Read an orthogonal single-volume MRC or CCP4 map using mrcfile.

    Spacing and origin in the header are in angstrom. The default uses
    the Cartesian ORIGIN fields. Use origin_mode='starts' for a map whose
    convention stores the origin in the first grid indices instead.
    """
    import mrcfile

    if origin_mode not in ("header", "starts"):
        invalid("origin_mode", "header or starts")
    with mrcfile.open(path, permissive=False) as mrc:
        header = mrc.header
        axes = [int(header[field]) - 1 for field in ("mapc", "mapr", "maps")]
        if sorted(axes) != [0, 1, 2] or not np.allclose(
            [float(header.cellb[field]) for field in ("alpha", "beta", "gamma")], 90
        ):
            invalid("path", "an MRC map on orthogonal Cartesian axes")
        spacing = np.array([float(mrc.voxel_size[axis]) for axis in "xyz"])
        if origin_mode == "starts":
            origin = np.zeros(3)
            origin[axes] = np.array(
                [header[field] for field in ("nxstart", "nystart", "nzstart")],
                dtype=float,
            )
            origin *= spacing
        else:
            origin = [float(header.origin[axis]) for axis in "xyz"]
        return DensityMap(
            mrc.data,
            spacing=puw.quantity(spacing, "angstrom"),
            origin=puw.quantity(origin, "angstrom"),
            resolution=resolution,
            axis_order="".join("xyz"[i] for i in reversed(axes)),
            mask=mask,
            provenance={
                "reader": "mrcfile",
                "reader_version": version("mrcfile"),
                "origin_convention": origin_mode,
                "source": str(path),
            },
        )


@dataclass(frozen=True)
class DensityRanking:
    """Scores of sampled structures in proposal order, with an explicit selection."""

    structure_indices: np.ndarray
    scores: np.ndarray
    accepted: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.density_ranking@1"
    _arrays = ("structure_indices", "scores", "accepted")

    @property
    def ranking(self):
        indices = np.flatnonzero(self.accepted)
        return self.structure_indices[
            indices[np.argsort(-self.scores[indices], kind="stable")]
        ]

    def save(self, path):
        write_result_archive(
            path,
            {
                "schema": self._schema,
                "score_unit": "dimensionless",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in self._arrays},
        )

    @classmethod
    def load(cls, path):
        arrays, meta = read_numeric_archive(path, cls._schema, cls._arrays)
        indices, scores, accepted = (arrays[key] for key in cls._arrays)
        parameters, attribution = meta.get("parameters"), meta.get("attribution")
        cutoff = (
            parameters.get("minimum_score") if isinstance(parameters, dict) else None
        )
        if (
            meta.get("score_unit") != "dimensionless"
            or not isinstance(attribution, dict)
            or not isinstance(cutoff, (float, int))
            or not -1 <= cutoff <= 1
            or indices.ndim != 1
            or not indices.size
            or indices.dtype.kind not in "iu"
            or (indices < 0).any()
            or np.unique(indices).size != len(indices)
            or scores.shape != indices.shape
            or scores.dtype.kind != "f"
            or np.isinf(scores).any()
            or (np.abs(scores[np.isfinite(scores)]) > 1).any()
            or accepted.dtype.kind != "b"
            or not np.array_equal(accepted, np.isfinite(scores) & (scores >= cutoff))
            or parameters.get("rejection_reasons") != _rejection_reasons(scores, cutoff)
        ):
            invalid(
                "path",
                "density scores and selected structures in the original proposal order",
            )
        return cls(**arrays, parameters=parameters, attribution=attribution)


def _score_threshold(value):
    value = scalar(value, "minimum_density_score")
    if not -1 <= value <= 1:
        invalid("minimum_density_score", "a correlation threshold in [-1, 1]")
    return value


def _rejection_reasons(scores, threshold):
    return [
        None
        if value >= threshold
        else "below_threshold"
        if np.isfinite(value)
        else "undefined_density"
        for value in scores
    ]


@signal(tags=["enm", "sampling", "cryo_em"])
@arg_digest()
def rank_sampled_density(
    samples, density_map, selection="all", *, minimum_density_score=-1.0
):
    """Score selected atoms in each sampled structure against a prepared map."""
    from .dynamics import SampledConformations
    from .sampling import ModeSamples

    if not isinstance(samples, (ModeSamples, SampledConformations)):
        invalid("samples", "a result from sample_modes or sample_conformations")
    if not isinstance(density_map, DensityMap):
        invalid("density_map", "a prepared DensityMap with explicit spatial units")
    minimum = _score_threshold(minimum_density_score)
    system = samples.molecular_system
    atoms = msm.select(system, selection=selection)
    if not len(atoms):
        invalid("selection", "at least one sampled atom")
    indices = samples.structure_indices
    coordinates = msm.get(
        system, selection=atoms, structure_indices=indices, coordinates=True
    )
    xyz = puw.get_value(coordinates, to_unit="nm")
    if not np.isfinite(xyz).all():
        invalid("samples", "finite coordinates for the selected atoms")
    scores = np.asarray([density_map._score(structure) for structure in xyz])
    context = {
        "density_map": density_map.parameters,
        "minimum_score": minimum,
        "source_atom_indices": samples.atom_indices[atoms].tolist(),
        "source_structure_index": samples.parameters.get("source_structure_index"),
        "rejection_reasons": _rejection_reasons(scores, minimum),
    }
    if isinstance(samples, ModeSamples):
        context["original_mode_indices"] = samples.mode_indices.tolist()
        context["coefficients"] = {
            "value": samples.coefficients_nm.tolist(),
            "unit": "nm",
        }
    else:
        context["parents"] = samples.parents.tolist()
        context["generations"] = samples.generations.tolist()
    return DensityRanking(
        indices,
        scores,
        np.isfinite(scores) & (scores >= minimum),
        context,
        {
            **record("rank_sampled_density", density_map._citations()),
            "sampling": samples.attribution,
        },
    )
