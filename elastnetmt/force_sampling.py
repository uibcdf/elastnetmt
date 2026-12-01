"""Geometric structures generated from a directional elastic-network response."""

from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking
from ._private.archive import (
    _chemical_states,
    _coordinates_nm,
    atom_axis,
    check_rigid_block_axes,
    read_snapshot_archive,
    write_snapshot_archive,
)
from ._private.arguments import invalid
from ._private.interpolation import (
    check_interpolation_engine,
    interpolation_references,
    prepare_projection,
    radial_interpolation_settings,
)
from ._private.network_analysis import ReducedNetwork
from ._private.rigid_sampling import output_blocks, rigid_coordinates
from ._pyunitwizard import puw
from .dynamics import _trajectory
from .model import AnisotropicNetworkModel
from .sampling import (
    _check_budget,
    _sampling_environment,
    _sampling_reference,
    _sampling_spectrum,
)
from .variants import BlockNetwork

_SCHEMA = "elastnetmt.force_response_samples@1"
_VSA_SCHEMA = "elastnetmt.force_response_with_environment@1"
_RTB_SCHEMA = "elastnetmt.force_response_rtb@1"
_FORCE_UNITS = "normalized spring units"
_ARRAYS = (
    "atom_indices",
    "node_indices_on_output",
    "source_node_indices",
    "forces",
    "response",
    "amplitudes_nm",
    "reference_coordinates_nm",
)
_SCHEMA_ARRAYS = {
    _SCHEMA: _ARRAYS,
    _VSA_SCHEMA: (*_ARRAYS, "environment_direction"),
    _RTB_SCHEMA: _ARRAYS,
}


@dataclass(frozen=True)
class ForceResponseSamples:
    """Mapped structures, input forces and the full directional response.

    Forces and the raw response use the normalized spring convention of
    ``respond_to_force``. The raw response has one Cartesian vector per
    modeled node. Each signed amplitude scales the same direction to give
    one structure. For RTB the amplitudes set the tangent RMS, and
    ``nodal_rms`` measures the finite motion. Atom indices map the output
    axis to the source system.
    """

    molecular_system: object
    atom_indices: np.ndarray
    node_indices_on_output: np.ndarray
    source_node_indices: np.ndarray
    forces: np.ndarray
    response: np.ndarray
    amplitudes_nm: np.ndarray
    reference_coordinates_nm: np.ndarray
    parameters: dict
    attribution: dict
    environment_direction: np.ndarray | None = None

    def __post_init__(self):
        for name in _SCHEMA_ARRAYS[self._archive_schema()]:
            array = np.array(getattr(self, name), copy=True)
            array.flags.writeable = False
            object.__setattr__(self, name, array)

    @property
    def structure_indices(self):
        """Zero-based indices in amplitude order."""
        return np.arange(len(self.amplitudes_nm))

    @property
    def node_atom_indices(self):
        """Original atom indices of the response vectors in model order."""
        return self.atom_indices[self.node_indices_on_output]

    @property
    def source_atom_indices(self):
        """Original atom indices of the applied forces in input order."""
        return self.node_atom_indices[self.source_node_indices]

    @property
    def amplitudes(self):
        """Requested signed nodal RMS amplitudes as a length quantity."""
        return puw.quantity(self.amplitudes_nm, "nm")

    @property
    def nodal_displacements(self):
        """Prescribed Cartesian length changes in structure and model order."""
        if self.parameters.get("reconstruction") == "rigid_blocks":
            displacement = (
                self._target_coordinates_nm()
                - self.reference_coordinates_nm[self.node_indices_on_output]
            )
        else:
            displacement = self._nodal_displacements_nm()
        return puw.quantity(displacement, "nm")

    @property
    def nodal_rms(self):
        """Realized nodal RMS from the returned structures, including finite RTB motion."""
        nodes = self.node_indices_on_output
        displaced = (
            _coordinates_nm(self.molecular_system)[:, nodes]
            - self.reference_coordinates_nm[nodes]
        )
        return puw.quantity(
            np.linalg.norm(displaced, axis=(1, 2)) / np.sqrt(len(nodes)), "nm"
        )

    @property
    def recovered_environment_atom_indices(self):
        """Original atom indices of the recovered environment in displacement order."""
        return np.asarray(
            self.parameters.get("recovered_environment_atom_indices", []), dtype=int
        )

    @property
    def environment_indices_on_output(self):
        """Output atom indices in the recovered environment's displacement order."""
        order = np.argsort(self.atom_indices)
        return order[
            np.searchsorted(
                self.atom_indices[order], self.recovered_environment_atom_indices
            )
        ]

    @property
    def environment_displacements(self):
        """Harmonic environment displacements as lengths, or None for an empty axis."""
        if self.environment_direction is None:
            return None
        return puw.quantity(self._environment_displacements_nm(), "nm")

    def _environment_displacements_nm(self):
        return self.amplitudes_nm[:, None, None] * self.environment_direction

    def _archive_schema(self):
        if self.parameters.get("reconstruction") == "rigid_blocks":
            return _RTB_SCHEMA
        return _SCHEMA if self.environment_direction is None else _VSA_SCHEMA

    def _nodal_displacements_nm(self):
        return self.amplitudes_nm[:, None, None] * _unit_direction(self.response)

    def _target_coordinates_nm(self):
        anchors = self.reference_coordinates_nm[self.node_indices_on_output]
        if self.parameters.get("reconstruction") == "rigid_blocks":
            blocks = self._rigid_blocks()
            return self._rigid_response_coordinates(anchors, blocks, blocks)
        return anchors + self._nodal_displacements_nm()

    def _rigid_blocks(self):
        return tuple(
            np.asarray(axis) for axis in self.parameters["model"]["rigid_blocks"]
        )

    def _rigid_response_coordinates(self, reference, blocks, target_blocks):
        anchors = self.reference_coordinates_nm[self.node_indices_on_output]
        return rigid_coordinates(
            reference,
            anchors,
            _unit_direction(self.response)[None],
            self.amplitudes_nm[:, None],
            blocks,
            target_blocks,
        )

    def save(self, path):
        """Save the generated MolSysMT structures, response and provenance."""
        _check_archive(self)
        schema = self._archive_schema()
        write_snapshot_archive(
            path,
            self.molecular_system,
            {
                "schema": schema,
                "unit": "nm",
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
            **{name: getattr(self, name) for name in _SCHEMA_ARRAYS[schema]},
        )

    @classmethod
    def load(cls, path):
        """Reopen an archived response and structures without solving the ENM."""
        system, arrays, metadata = read_snapshot_archive(
            path, _SCHEMA_ARRAYS, unit="nm"
        )
        result = cls(
            system,
            **arrays,
            parameters=metadata["parameters"],
            attribution=metadata["attribution"],
        )
        if metadata["schema"] != result._archive_schema():
            invalid("path", "an archive schema matching the response reconstruction")
        _check_archive(result)
        return result


def _unit_direction(response):
    scale = np.max(np.abs(response))
    if scale == 0:
        return response
    scaled = response / scale
    return scaled / np.sqrt(np.mean(np.sum(scaled**2, axis=1)))


def _check_archive(result):
    settings = result.parameters
    count = settings.get("source_atom_count")
    n_modes, total = settings.get("n_modes"), settings.get("total_modes")
    if (
        type(count) is not int
        or type(n_modes) is not int
        or type(total) is not int
        or not 1 <= n_modes <= total
        or settings.get("force_units") != _FORCE_UNITS
    ):
        invalid("path", "recorded force units, spectrum and source atom count")
    atoms = atom_axis(result.atom_indices, count)
    nodes = atom_axis(result.node_indices_on_output, len(atoms))
    sources = atom_axis(result.source_node_indices, len(nodes))
    model = settings.get("model")
    labels = model.get("node_map") if isinstance(model, dict) else None
    if not isinstance(labels, dict) or not np.array_equal(
        labels.get("atom_index"), atoms[nodes]
    ):
        invalid("path", "a response node map consistent with the source model")
    n_structures = result.amplitudes_nm.size
    if not n_structures:
        invalid("path", "at least one saved response structure")
    coordinates = _coordinates_nm(result.molecular_system)
    for values, shape in (
        (result.amplitudes_nm, (n_structures,)),
        (result.forces, (len(sources), 3)),
        (result.response, (len(nodes), 3)),
        (result.reference_coordinates_nm, (len(atoms), 3)),
        (coordinates, (n_structures, len(atoms), 3)),
    ):
        if (
            values.shape != shape
            or values.dtype.kind not in "iuf"
            or not np.isfinite(values).all()
        ):
            invalid("path", "finite numerical data on the response axes")
    if np.any(result.amplitudes_nm) and not np.any(result.response):
        invalid("path", "a nonzero response for nonzero amplitudes")
    if settings.get("reconstruction") == "rigid_blocks":
        blocks = model.get("rigid_blocks")
        output = settings.get("rigid_block_indices_on_output")
        check_rigid_block_axes(blocks, output, nodes, len(atoms))
        if settings.get("amplitude_metric") != "tangent_cartesian_nodal_rms":
            invalid("path", "the recorded RTB tangent amplitude metric")
        expected = result._rigid_response_coordinates(
            result.reference_coordinates_nm,
            result._rigid_blocks(),
            [np.asarray(axis) for axis in output],
        )
        if not np.allclose(coordinates, expected, rtol=1e-12, atol=1e-12):
            invalid(
                "path", "coordinates consistent with the saved rigid-block response"
            )
    elif not np.allclose(
        coordinates[:, nodes], result._target_coordinates_nm(), rtol=1e-12, atol=1e-12
    ):
        invalid("path", "nodal coordinates consistent with the saved response")
    _check_environment(result, model, atoms, coordinates)
    if (
        _chemical_states(result.molecular_system, n_structures)
        != [settings.get("source_chemical_state_index")] * n_structures
    ):
        invalid("path", "the recorded chemical state for every response structure")


def _check_environment(result, model, atoms, coordinates):
    count = result.parameters["source_atom_count"]
    recovered = atom_axis(
        result.parameters.get("recovered_environment_atom_indices", []),
        count,
        allow_empty=True,
    )
    relaxation = model.get("relaxation")
    if relaxation is None:
        if len(recovered) or result.environment_direction is not None:
            invalid("path", "a VSA model for harmonic environment recovery")
        return
    if not isinstance(relaxation, dict):
        invalid("path", "a VSA environment description")
    environment = atom_axis(
        relaxation.get("environment_atom_indices"), count, allow_empty=True
    )
    if not np.array_equal(
        recovered, environment[np.isin(environment, atoms)]
    ) or np.any(np.isin(environment, result.node_atom_indices)):
        invalid("path", "the selected harmonic environment atom axis")
    field = result.environment_direction
    if not len(recovered):
        if field is not None:
            invalid("path", "the recovered atom axis of the saved environment field")
        return
    if (
        field is None
        or relaxation.get("environment_map_retained") is not True
        or field.shape != (len(recovered), 3)
        or field.dtype.kind not in "iuf"
        or not np.isfinite(field).all()
    ):
        invalid("path", "finite directions on the recovered environment axis")
    positions = result.environment_indices_on_output
    expected = (
        result.reference_coordinates_nm[positions]
        + result._environment_displacements_nm()
    )
    if not np.allclose(coordinates[:, positions], expected, rtol=1e-12, atol=1e-12):
        invalid(
            "path",
            "environment coordinates consistent with the saved harmonic response",
        )


@signal(tags=["enm", "sampling", "response"])
@arg_digest()
def sample_force_response(
    model,
    forces,
    sources=None,
    *,
    amplitudes,
    n_modes="all",
    sparse=False,
    spectrum=None,
    max_structures=256,
    output_selection="auto",
    reconstruction=None,
    interpolation_scope="component",
    interpolation_engine="vectorized",
    eigen_tolerance=1e-8,
    max_iterations=100,
    skip_digestion=False,
):
    """Generate isolated ANM, RTB or VSA structures from a force response.

    Provide one normalized force vector per source. An explicit list of model
    node positions gives the force order. A selection string uses
    the model's node order. ``n_modes`` uses all positive modes by default or
    the lowest requested number. With a finite cutoff on an ordinary ANM,
    ``sparse=True`` uses a certified eigensolve for an explicit mode count.
    Pass a previously solved low-mode window as ``spectrum`` to reuse it on
    its original model with ``sparse=False``.

    Give a scalar or vector of signed lengths for ``amplitudes``. Absolute
    values give the requested RMS across all modeled nodes. Positive values
    follow the computed response, negative values reverse it and zero gives
    the reference structure. The lengths set the scale of geometric proposals.

    With a Cartesian VSA reduction, forces and RMS amplitudes refer to
    the retained nodes. By default recover the environment if built with
    ``retain_environment=True``, or return the retained nodes otherwise.
    Use ``output_selection=None`` for modeled atoms only. By default each
    residue with one anchor follows that anchor and other residues stay fixed.
    Set ``reconstruction="radial"`` for linear radial interpolation with
    an affine tail, or ``reconstruction="lindelint"`` for LinDelInt.
    Both follow the selected interpolation scope. The archive retains the
    original forces, selected spectrum, full raw response and the generated
    structures in amplitude order.

    RTB uses finite rigid-block transforms by default. Its signed amplitudes
    refer to the tangent nodal RMS and ``nodal_rms`` reports the realized RMS
    after rotation. ``nodal_displacements`` gives the finite displacements.
    """
    reduced = type(model) is ReducedNetwork and model._components == 3
    rigid = type(model) is BlockNetwork
    if (
        not (isinstance(model, AnisotropicNetworkModel) or reduced or rigid)
        or model._network.periodic
    ):
        invalid("model", "an isolated Cartesian ANM, RTB or VSA reduction")
    if rigid and not model._block_axes:
        invalid("model", "an RTB model with the partition from rigid_blocks")
    if reconstruction is None:
        reconstruction = "rigid_blocks" if rigid else "residue"
    choices = ("rigid_blocks",) if rigid else ("residue", "lindelint", "radial")
    if reconstruction not in choices:
        invalid("reconstruction", f"{' or '.join(choices)} for this force response")
    check_interpolation_engine(reconstruction, interpolation_engine)
    if puw.is_quantity(forces):
        invalid("forces", "numerical vectors in normalized spring units")
    if amplitudes is None or amplitudes.ndim > 1 or not amplitudes.size:
        invalid("amplitudes", "a signed length or a nonempty vector of signed lengths")
    amplitudes = np.atleast_1d(amplitudes)
    _check_budget(len(amplitudes), max_structures)
    template, atoms, nodes, reference = _sampling_reference(model, output_selection)
    sources = model._axis(sources, "sources")
    values = model._force_values(forces, sources)
    spectrum = _sampling_spectrum(model, spectrum, sparse)
    if sparse:
        if type(model) is not AnisotropicNetworkModel or n_modes == "all":
            invalid("sparse", "an ordinary finite-cutoff ANM and an explicit n_modes")
        with _without_tracking():
            spectrum = model.get_low_modes(
                n_modes, eigen_tolerance=eigen_tolerance, max_iterations=max_iterations
            )

    response, used, total = spectrum._force_response(
        values, sources, spectrum._axis(None), n_modes
    )
    if not used:
        invalid("n_modes", "at least one positive mode for a force response")
    if not np.isfinite(response).all():
        invalid("forces", "a finite directional response")
    displaced = np.any(amplitudes)
    if displaced:
        response_scale = np.max(np.abs(response))
        force_scale = np.max(np.abs(values))
        # Bound compliance using the lowest positive eigenvalue and the mass metric.
        # Reject normalization of roundoff from forces in the modal null space.
        lowest = np.min(spectrum._eigenvalues[spectrum._eigenvalues > 0])
        if reduced:
            lowest *= model._minimum_effective_mass
        with np.errstate(over="ignore", under="ignore"):
            signal_scale = response_scale / force_scale * lowest if force_scale else 0
        if signal_scale <= np.finfo(float).eps * response.size:
            invalid("forces", "a resolved directional response for nonzero amplitudes")

    scope = (
        None
        if rigid
        else "residue"
        if reconstruction == "residue"
        else interpolation_scope
    )
    state = _chemical_states(template, 1)[0]
    group_state = state if scope == "component" and state is not None else "reference"
    engine = None
    methods = ["PRS", f"molsysmt:{msm.__version__}"]
    anchor_atoms, anchor_coordinates, direction, recovered = _sampling_environment(
        model, atoms, reference[nodes], _unit_direction(response)[None]
    )
    target_blocks = (
        output_blocks(
            model.molecular_system, model.atom_indices, atoms, model._block_axes
        )
        if rigid
        else ()
    )
    if rigid and displaced:
        coordinates = rigid_coordinates(
            reference,
            reference[nodes],
            direction,
            amplitudes[:, None],
            model._block_axes,
            target_blocks,
        )
    elif displaced:
        projection = prepare_projection(
            model.molecular_system,
            anchor_atoms,
            atoms,
            scope,
            chemical_state=group_state,
        )
        fields, engine = projection.apply_cartesian(
            anchor_coordinates,
            direction,
            reference,
            interpolation_engine,
            reconstruction=reconstruction,
        )
        if scope == "residue" and len(projection.anchor_targets) > np.count_nonzero(
            np.isin(atoms, anchor_atoms)
        ):
            methods.append("residue_extension")
        with np.errstate(over="ignore", invalid="ignore"):
            coordinates = reference + amplitudes[:, None, None] * fields[0]
    else:
        coordinates = np.broadcast_to(reference, (len(amplitudes), *reference.shape))
    if not np.isfinite(coordinates).all():
        invalid("amplitudes", "finite displaced coordinates")

    system = _trajectory(template, coordinates)
    metadata = spectrum._model_metadata()
    metadata.pop("source_frame", None)
    if used < total:
        metadata["spectrum"] = "partial"
    environment_direction = None
    if recovered is not None and len(recovered):
        environment_direction = direction[0, np.isin(anchor_atoms, recovered)]
    return ForceResponseSamples(
        system,
        atoms,
        nodes,
        sources,
        values,
        response,
        amplitudes,
        reference,
        parameters={
            "model": metadata,
            "n_modes": used,
            "total_modes": total,
            "force_units": _FORCE_UNITS,
            "source_atom_count": int(msm.get(model.molecular_system, n_atoms=True)),
            "source_structure_index": model._input_structure_index,
            "source_chemical_state_index": state,
            "reconstruction": reconstruction,
            "interpolation_scope": scope,
            "interpolation_engine": engine,
            **radial_interpolation_settings(engine),
            "component_chemical_state": group_state if scope == "component" else None,
            **(
                {"recovered_environment_atom_indices": recovered.tolist()}
                if reduced
                else {}
            ),
            **(
                {
                    "rigid_block_indices_on_output": [
                        axis.tolist() for axis in target_blocks
                    ],
                    "amplitude_metric": "tangent_cartesian_nodal_rms",
                }
                if rigid
                else {}
            ),
        },
        attribution=spectrum._credit(
            "sample_force_response", *methods, *interpolation_references(engine)
        ),
        environment_direction=environment_direction,
    )
