"""NH-R7. Measure local rotation gaps on signed single-mode ANM samples."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import amide_direction as direction
from . import amide_free as free
from . import amide_linear as linear
from . import amide_linear_study as previous
from . import amide_order_data as data
from . import amide_orientation_study as axes
from . import interface_resolution as ir
from . import mbp_partner as mb

BASE = free.BASE.with_name("2026-12-27-amide-modal")
PROTOCOL = BASE.with_name(BASE.name + "-protocol.md")
ARCHIVE = BASE.with_suffix(".json.gz")
GRID = (0.05, 0.10, 0.25, 0.50, 1.00)
DESIGNS = ("fixed_rms", "modal_load")
SIGNS = (-1, 1)


def inputs():
    return {
        p.name: mb.digest(p)
        for p in (
            PROTOCOL,
            direction.ARCHIVE,
            axes.MEASUREMENTS,
            free.PANEL,
            direction.prior.PRED,
            previous.BASE.with_suffix(".sha256"),
        )
    }


def window(values):
    """Keep the full block containing the third mode, including chained ties."""
    values = np.asarray(values)
    if (
        values.ndim != 1
        or len(values) < 3
        or not np.isfinite(values).all()
        or values[0] <= ir.ATOL
        or np.any(np.diff(values) < 0)
    ):
        raise ValueError("Unresolved internal spectrum")
    separate = ~np.isclose(values[1:], values[:-1], atol=1e-10, rtol=1e-8)
    blocks = np.r_[0, np.cumsum(separate)]
    return blocks[blocks <= blocks[2]]


def coefficients(ratio):
    """Design × amplitude × sign, in Å for a mode with unit nodal RMS."""
    return np.array([1.0, ratio])[:, None, None] * np.asarray(GRID)[:, None] * SIGNS


def sample(model, xyz, k, ratio):
    """Obtain measured displacement vectors from the actual sampled structures."""
    v = model.get_modes()[k]
    norm = np.linalg.norm(v)
    np.testing.assert_allclose(norm, 1, atol=ir.ATOL, rtol=0)
    orientation = np.sign(v.flat[np.argmax(np.abs(v))])
    coeff = coefficients(ratio)
    result = enm.sample_modes(
        model,
        modes=[k],
        coefficients=puw.quantity(np.r_[0.0, orientation * coeff.ravel()], "angstrom"),
        output_selection=None,
    )
    np.testing.assert_array_equal(result.node_atom_indices, model.atom_indices)
    system = result.molecular_system
    np.testing.assert_allclose(mb.coordinates(system)[0], xyz, atol=ir.ATOL, rtol=0)
    nodes = result.node_indices_on_output
    vectors = msm.structure.get_vectors(
        system,
        selection=nodes,
        selection_2=nodes,
        pairs=True,
        structure_indices=[0] * coeff.size,
        structure_indices_2=result.structure_indices[1:],
        pbc=False,
        num_threads=1,
    )
    d = puw.get_value(vectors, to_unit="angstrom").reshape(*coeff.shape, *xyz.shape)
    expected = orientation * coeff[..., None, None] * np.sqrt(len(xyz)) * v
    np.testing.assert_allclose(d, expected, atol=ir.ATOL, rtol=0)
    np.testing.assert_allclose(
        puw.get_value(result.nodal_rms, to_unit="angstrom")[1:],
        np.abs(coeff.ravel()),
        atol=ir.ATOL,
        rtol=0,
    )
    return d


def measure(model, xyz, triads, probes, reference, label):
    """Store mode × design × amplitude × sign, followed by site for the gap."""
    full = model.get_eigenvalues(include_rigid_modes=True)
    values = model.get_eigenvalues()
    if len(full) != len(values) + 6 or np.max(np.abs(full[:6])) > ir.ATOL:
        raise ValueError("Unresolved rigid modes")
    np.testing.assert_allclose(values[0], reference["lowest"], atol=1e-10, rtol=1e-8)
    blocks = window(values)
    n = len(blocks)
    modes = model.get_modes()[:n].reshape(n, -1)
    np.testing.assert_allclose(modes @ ir.rigid_basis(xyz, 3), 0, atol=ir.ATOL, rtol=0)
    moves = np.stack(
        [sample(model, xyz, k, values[0] / v) for k, v in enumerate(values[:n])]
    )
    lengths = np.linalg.norm(moves, axis=-1)
    rms = np.sqrt(np.mean(lengths**2, axis=-1))
    flat = moves.reshape(-1, *xyz.shape)
    finite, approx = linear.predict(xyz[triads], flat[:, triads], probes, [1.0])
    gap = direction.error(finite, approx).reshape(*rms.shape, len(triads))
    np.testing.assert_allclose(gap[0, 0], gap[0, 1], atol=direction.ATOL, rtol=0)
    return dict(
        eigenvalues=values[: n + 1].tolist(),  # Include the boundary witness.
        blocks=blocks.tolist(),
        rms=data.quantity(rms, "angstrom", label + ".rms"),
        peak=data.quantity(lengths.max(axis=-1), "angstrom", label + ".peak"),
        **direction.archive_errors(label, dict(gap=gap)),
    )


def protein(path):
    code = path.stem
    case = free.panel()[code]
    if mb.digest(path) != case["cif"]:
        raise ValueError("Changed NH-R3 coordinates " + code)
    old = previous.previous()[code]
    mapping = direction.mappings()[code]
    references = json.loads(axes.MEASUREMENTS.read_text())["panel"][code]
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    probes = direction.vectors(system, np.asarray(old["pairs"]))["directions"]
    if len(probes) != case["n_structures"] or len(references) != len(probes):
        raise ValueError("Incomplete coordinate ensemble")
    ca = np.asarray(mapping["ca"])
    sites = np.asarray(old["positions"]) - 1 - mapping["offset"]
    triads = sites[:, None] + np.arange(-1, 2)
    xyz = mb.coordinates(system)[:, ca]
    structures = []
    for i, reference in enumerate(references):
        if reference["structure_index"] != i:
            raise ValueError("Changed NH-R4 structure ordering")
        try:
            model = ir.network(msm.extract(system, structure_indices=i), ca, "anm12")
            entry = measure(
                model,
                xyz[i],
                triads,
                probes[i],
                reference["models"]["anm12"],
                f"modal.{code}.{i}",
            )
        except Exception as exc:
            raise ValueError(f"Unresolved {code} structure_index={i}") from exc
        structures.append(dict(structure_index=i, **entry))
    return dict(positions=old["positions"], structures=structures)


def generate(path):
    """Each job checks the same six-source reference panel and samples one deposit."""
    import ackredit

    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R7 modal rotations", context=versions) as cap,
        enm.attribution(),
    ):
        linear.controls()
        panel = {path.stem: protein(path)}
        record("NH-R7 coordinates and fits", [f"molsysmt:{msm.__version__}"])
        with ackredit.scope("NH-R7 reference panel"):
            for ref, role, context in direction.credits():
                key = "doi:" + ref["doi"]
                ackredit.register_item(id=key, **{"type": "article", **ref})
                ackredit.track_item(key, roles=[role], context=context)
    return dict(
        inputs=inputs(),
        versions=versions,
        designs=DESIGNS,
        signs=SIGNS,
        grid=data.quantity(np.asarray(GRID), "angstrom", "modal.grid"),
        panel=panel,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path, help="One original CODE.cif")
    args = parser.parse_args()
    print(
        json.dumps(generate(args.coordinates), separators=(",", ":"), allow_nan=False)
    )
