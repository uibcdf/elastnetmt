"""Render saved or in-memory ENM results on the corresponding viewer atoms."""

import molsysmt as msm
import numpy as np

from elastnetmt import pyunitwizard as puw
from elastnetmt._private.arguments import invalid
from elastnetmt._private.network_analysis import coordinate_digest


def _check_geometry(view, metadata, frame):
    molecular_system = view.molsys
    if molecular_system is None:
        invalid("view", "a loaded molecular system")
    indices = metadata.get("node_map", {}).get("atom_index")
    if indices is None or len(indices) == 0:
        invalid("result", "the source atom mapping saved with the calculation")
    coordinates = msm.get(
        molecular_system,
        element="atom",
        selection=indices,
        structure_indices=frame,
        coordinates=True,
    )
    if coordinate_digest(puw.get_value(coordinates[0], to_unit="nm")) != metadata.get(
        "coordinate_digest_nm"
    ):
        invalid("view", "the saved result's mapped source geometry")


def _check_mapped_input(view, metadata, structure_index):
    _check_geometry(view, metadata, structure_index)
    labels = metadata["node_map"]
    fields = {
        key: True
        for key in ("atom_name", "chain_id", "group_id", "group_index")
        if labels.get(key) is not None
    }
    if fields:
        observed = msm.get(
            view.molsys,
            element="atom",
            selection=labels["atom_index"],
            output_type="dictionary",
            **fields,
        )
        if any(not np.array_equal(observed[key], labels[key]) for key in fields):
            invalid(
                "result", "atom and residue identifiers matching the loaded structure"
            )


def _region(view, atoms, tag, representation="ball-and-stick"):
    region = view.regions.get(tag)
    if region is not None and (
        list(region.atom_indices) != atoms or region.representation != representation
    ):
        view.regions.delete(tag)
        region = None
    if region is None:
        region = view.regions.add(
            atom_indices=atoms, tag=tag, representation=representation
        )
    return region


def _paint_receivers(
    view,
    atoms,
    values,
    palette,
    tag,
    value_range=None,
    *,
    representation="ball-and-stick",
):
    order = np.argsort(atoms)
    order = order[np.isfinite(values[order])]
    if not len(order):
        invalid("response", "at least one finite response to color")
    region = _region(view, atoms[order].tolist(), tag, representation)
    region.set_color_by_values(values[order], palette=palette, value_range=value_range)
    return region


def render_scan_target(
    view,
    scan,
    *,
    target=None,
    frame=0,
    color="orange",
    representation="ball-and-stick",
    tag="elastnetmt:scan",
):
    """Highlight a scan target's model atoms, defaulting to the first ranked target.

    Set representation=None to apply a color layer over existing geometry.
    """
    _check_geometry(view, scan.metadata, frame)
    label = scan.ranking[0] if target is None else target
    region = _region(view, sorted(scan.atom_indices_for(label)), tag, representation)
    region.set_color(color)
    return region


def render_response(
    view,
    response,
    *,
    source_atom=None,
    frame=0,
    palette="viridis",
    tag="elastnetmt:response",
    value_range=None,
):
    """Color receiver atoms from one source row or the aggregate sensitivity.

    Use the public normalized system in the viewer and verify the recorded
    geometry against the response. Use the ``frame`` argument to specify a
    nonzero viewer structure index.
    """
    _check_geometry(view, response.metadata, frame)
    if source_atom is None:
        values = response.sensitivity
    else:
        sources = np.flatnonzero(response.source_atoms == source_atom)
        if not len(sources):
            invalid("source_atom", "an atom on the saved response's source axis")
        values = response.matrix[sources[0]]
    return _paint_receivers(
        view, response.receiver_atoms, values, palette, tag, value_range
    )


def render_prs_robustness(
    view,
    summary,
    *,
    metric="median_delta",
    structure_index=0,
    value_range=None,
    tag="elastnetmt:prs-robustness",
    representation="ball-and-stick",
):
    """Color mapped reference receivers by median change or top-k frequency.

    The viewer must contain the geometry of the first complete reference
    configuration. Median change uses a symmetric scale by default.
    Top-k frequency defaults to the common interval from zero to one.
    Pass the same `value_range` to compare multiple scenes on one scale.
    Set `representation=None` to color the existing molecular representation.
    """
    _check_mapped_input(view, summary.reference_metadata, structure_index)
    if metric == "median_delta":
        values = summary.median_delta
        palette = ["#2166ac", "#f7f7f7", "#b2182b"]
        if value_range is None:
            bound = float(np.max(np.abs(values[np.isfinite(values)]), initial=0)) or 1.0
            value_range = [-bound, bound]
    elif metric == "top_k_fraction":
        values = summary.top_k_fraction
        palette = "viridis"
        if value_range is None:
            value_range = [0.0, 1.0]
    else:
        invalid("metric", "median_delta or top_k_fraction")
    return _paint_receivers(
        view,
        summary.reference_atoms,
        values,
        palette,
        tag,
        value_range,
        representation=representation,
    )
