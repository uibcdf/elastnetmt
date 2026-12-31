"""Portable result snapshots using MolSysMT's public H5MSM interface."""

import hashlib
import json
from dataclasses import fields
from pathlib import Path
from tempfile import TemporaryDirectory

import molsysmt as msm
import numpy as np

from .._pyunitwizard import puw
from .arguments import invalid
from .network_analysis import write_result_archive


class NumericResultArchive:
    """Persist named dataclass arrays with their fixed units and original metadata."""

    @classmethod
    def _numeric_fields(cls):
        return [f for f in fields(cls) if f.name not in ("parameters", "attribution")]

    def _archive_data(self):
        """Return the same numeric fields and provenance for nested archives."""
        return (
            {f.name: getattr(self, f.name) for f in self._numeric_fields()},
            {
                "schema": self._schema,
                "units": self._units,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
        )

    def save(self, path):
        """Write the numerical result, its axes, units and scientific provenance."""
        arrays, meta = self._archive_data()
        write_result_archive(path, meta, **arrays)

    @classmethod
    def load(cls, path):
        """Read a validated result without executing the original calculation."""
        numeric = cls._numeric_fields()
        arrays, meta = read_numeric_archive(
            path, cls._schema, [f.name for f in numeric]
        )
        return cls._from_archive(arrays, meta)

    @classmethod
    def _from_archive(cls, arrays, meta):
        """Validate a standalone or embedded result without solving it again."""
        numeric = cls._numeric_fields()
        if (
            not isinstance(meta, dict)
            or meta.get("schema") != cls._schema
            or meta.get("units") != cls._units
            or not isinstance(meta.get("parameters"), dict)
            or not isinstance(meta.get("attribution"), dict)
            or any(
                a.dtype.kind not in "iuf" or not np.isfinite(a).all()
                for a in arrays.values()
            )
        ):
            invalid(
                "path", "finite numeric data with the recorded units and provenance"
            )
        for f in numeric:
            if f.type is float:
                if arrays[f.name].shape != ():
                    invalid("path", f"a scalar {f.name}")
                arrays[f.name] = float(arrays[f.name])
        result = cls(
            **arrays, parameters=meta["parameters"], attribution=meta["attribution"]
        )
        result._check_archive()
        return result


def numeric_digest(meta, arrays):
    """Bind numeric blocks to their names, shapes, types and metadata."""
    digest = hashlib.sha256(json.dumps(meta, allow_nan=False).encode())
    for name, value in sorted(arrays.items()):
        block = np.ascontiguousarray(value)
        digest.update(str((name, block.shape, block.dtype.str)).encode())
        digest.update(memoryview(block).cast("B"))
    return digest.hexdigest()


def read_numeric_archive(path, schema, array_names):
    """Read an exact NPZ payload and its JSON metadata with pickle disabled."""
    with np.load(path, allow_pickle=False) as archive:
        if set(archive.files) != {"metadata", *array_names}:
            invalid("path", f"the fields of {schema}")
        raw = archive["metadata"]
        if raw.ndim != 0 or raw.dtype.kind != "U":
            invalid("path", f"JSON metadata for {schema}")
        try:
            metadata = json.loads(raw.item())
        except json.JSONDecodeError:
            invalid("path", f"JSON metadata for {schema}")
        if not isinstance(metadata, dict) or metadata.get("schema") != schema:
            invalid("path", f"the {schema} result format")
        return {name: archive[name] for name in array_names}, metadata


def molecular_payload(molecular_system):
    with TemporaryDirectory() as directory:
        h5msm = Path(directory) / "structures.h5msm"
        msm.h5msm.write(molecular_system, str(h5msm), format_version="1.0")
        return np.frombuffer(h5msm.read_bytes(), dtype=np.uint8)


def checked_payload(raw, digest, label):
    if raw.ndim != 1 or raw.dtype != np.uint8 or not raw.size:
        invalid("path", f"a native {label} payload")
    if hashlib.sha256(raw).hexdigest() != digest:
        invalid("path", f"a {label} payload matching the archive")
    return raw.tobytes()


def read_molecular_payload(raw, digest):
    payload = checked_payload(raw, digest, "H5MSM")
    with TemporaryDirectory() as directory:
        h5msm = Path(directory) / "structures.h5msm"
        h5msm.write_bytes(payload)
        return msm.h5msm.read(str(h5msm))


def write_snapshot_archive(path, molecular_system, metadata, **arrays):
    """Write numerical arrays and a checksummed H5MSM snapshot to a new NPZ."""
    snapshot = molecular_payload(molecular_system)
    write_result_archive(
        path,
        {**metadata, "h5msm_sha256": hashlib.sha256(snapshot).hexdigest()},
        h5msm=snapshot,
        **arrays,
    )


def read_snapshot_archive(path, schema, array_names=(), *, unit=None):
    """Read a snapshot and attribution, with array names shared or keyed by schema."""
    if isinstance(schema, dict):
        fields = schema
    else:
        schemas = (schema,) if isinstance(schema, str) else schema
        fields = dict.fromkeys(schemas, array_names)
    with np.load(path, allow_pickle=False) as archive:
        if "metadata" not in archive.files:
            invalid("path", "metadata for a molecular snapshot archive")
        metadata_array = archive["metadata"]
        if metadata_array.ndim != 0 or metadata_array.dtype.kind != "U":
            invalid("path", f"JSON metadata for {schema}")
        try:
            metadata = json.loads(metadata_array.item())
        except json.JSONDecodeError:
            invalid("path", f"JSON metadata for {schema}")
        recorded_schema = metadata.get("schema") if isinstance(metadata, dict) else None
        if (
            not isinstance(recorded_schema, str)
            or recorded_schema not in fields
            or (unit is not None and metadata.get("unit") != unit)
            or not all(
                isinstance(metadata.get(key), dict)
                for key in ("parameters", "attribution")
            )
        ):
            invalid("path", f"metadata and recorded units for {schema}")
        array_names = fields[recorded_schema]
        if set(archive.files) != {"metadata", "h5msm", *array_names}:
            invalid("path", f"the fields of {recorded_schema}")
        snapshot = archive["h5msm"]
        arrays = {name: archive[name] for name in array_names}
    return (
        read_molecular_payload(snapshot, metadata.get("h5msm_sha256")),
        arrays,
        metadata,
    )


def _coordinates_nm(molecular_system):
    coordinates = msm.get(molecular_system, coordinates=True)
    if coordinates is None:
        invalid("molecular_system", "stored Cartesian coordinates")
    return np.asarray(puw.get_value(coordinates, to_unit="nm"), dtype=float)


def _chemical_states(molecular_system, count):
    states = msm.get(molecular_system, structure_chemical_state_index=True)
    if states is None:
        return [None] * count
    return [
        int(state) if isinstance(state, (int, np.integer)) else None for state in states
    ]


def compose_atom_maps(atom_maps):
    """Use MolSysMT's public map composer across the namespace move."""
    compose = getattr(msm.element.atom, "compose_atom_maps", None)
    if compose is None:
        compose = msm.compose_atom_maps
    return compose(atom_maps)


def atom_axis(raw, size=None, *, allow_empty=False):
    """Validate distinct atom IDs, bounding local positions when size is known."""
    if isinstance(raw, list) and any(type(index) is not int for index in raw):
        invalid("path", "integer atom indices on the recorded axes")
    try:
        axis = np.asarray(raw)
    except (TypeError, ValueError):
        invalid("path", "one-dimensional atom maps for the archive")
    if axis.ndim == 1 and not axis.size and allow_empty:
        return np.empty(0, dtype=int)
    if (
        axis.ndim != 1
        or not axis.size
        or axis.dtype.kind not in "iu"
        or np.any(axis < 0)
        or (size is not None and np.any(axis >= size))
        or np.unique(axis).size != axis.size
    ):
        invalid("path", "distinct, in-bounds atom indices on the recorded axes")
    return axis


def check_crystal_mapping(metadata, nodes):
    """Validate the original PDB and merged atom axes of a finite crystal shell."""
    if "crystal" not in metadata:
        return
    crystal = metadata["crystal"]
    relaxation = metadata.get("relaxation")
    if (
        not isinstance(crystal, dict)
        or not isinstance(relaxation, dict)
        or relaxation.get("environment_motion") not in ("fixed", "relaxed")
        or any(
            type(crystal.get(key)) is not int or crystal[key] < 0
            for key in ("structure_index", "lattice_shell")
        )
        or not isinstance(crystal.get("copies"), list)
        or not crystal["copies"]
    ):
        invalid("path", "a crystal shell and its environment motion")
    source = atom_axis(crystal.get("source_atom_indices"))
    # The merge places the asymmetric unit first, in ascending PDB atom order.
    if not np.array_equal(np.searchsorted(np.sort(source), source), nodes):
        invalid("path", "crystal reference atoms in model node order")
    seen = set()
    mapped = []
    for copy in crystal["copies"]:
        if not isinstance(copy, dict):
            invalid("path", "a mapped crystal copy")
        operation, shift = copy.get("operation_id"), copy.get("lattice_shift")
        if (
            type(operation) is not int
            or operation < 1
            or not isinstance(shift, list)
            or len(shift) != 3
            or any(
                type(x) is not int or abs(x) > crystal["lattice_shell"] for x in shift
            )
            or (operation, *shift) in seen
        ):
            invalid("path", "distinct crystal operations and shifts within the shell")
        seen.add((operation, *shift))
        original = atom_axis(copy.get("source_atom_indices"))
        destinations = atom_axis(copy.get("environment_atom_indices"))
        if len(original) != len(destinations) or not np.isin(original, source).all():
            invalid("path", "one selected PDB atom per crystal site")
        mapped.extend(destinations)
    environment = atom_axis(relaxation.get("environment_atom_indices"))
    if not np.array_equal(mapped, environment) or not np.array_equal(
        environment, np.arange(len(nodes), len(nodes) + len(mapped))
    ):
        invalid("path", "crystal sites covering the merged environment in order")


def check_rigid_block_axes(blocks, output, node_positions, atom_count):
    if (
        not isinstance(blocks, list)
        or not blocks
        or not isinstance(output, list)
        or len(blocks) != len(output)
    ):
        invalid("path", "paired RTB partitions on the node and output axes")
    blocks = [atom_axis(axis, len(node_positions)) for axis in blocks]
    output = [atom_axis(axis, atom_count) for axis in output]
    if (
        not np.array_equal(
            np.sort(np.concatenate(blocks)), np.arange(len(node_positions))
        )
        or len(np.unique(np.concatenate(output))) != sum(map(len, output))
        or any(
            not np.isin(node_positions[block], axis).all()
            for block, axis in zip(blocks, output, strict=True)
        )
    ):
        invalid("path", "disjoint RTB blocks that preserve modeled-node membership")
