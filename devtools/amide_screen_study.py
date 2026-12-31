"""Freeze NH-R8 review priorities from Cα proposals, without reading NH-R7 gaps."""

import argparse
import gzip
import json
import sys
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._ackredit import record

from . import amide_direction as direction
from . import amide_free as free
from . import amide_modal_study as modal
from . import amide_order_data as data
from . import amide_screen as screen
from . import interface_resolution as ir
from . import mbp_partner as mb

BASE = free.BASE.with_name("2026-12-27-amide-screen")
PROTOCOL = BASE.with_name(BASE.name + "-protocol.md")
PRED = BASE.with_name(BASE.name + "-predictions.json.gz")
FREEZE = BASE.with_name(BASE.name + "-freeze.sha256")


def inputs():
    return {
        p.name: mb.digest(p)
        for p in (
            PROTOCOL,
            free.PANEL,
            direction.prior.PRED,
            modal.BASE.with_suffix(".sha256"),
            modal.axes.REFERENCES,
        )
    }


def credits():
    for ref, role, context in direction.credits():
        if role == "experimental_structures":
            yield ref, role, dict(pdb=context["pdb"], use="deposited Cα coordinates")
        elif role == "scientific_criterion":
            yield ref, role, dict(method="MolSysMT synthetic triplet fit")


def protein(path, case, mapping):
    code = path.stem
    if mb.digest(path) != case["cif"]:
        raise ValueError("Changed NH-R3 coordinates " + code)
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    ca = np.asarray(mapping["ca"])
    sites = np.asarray(mapping["positions"]) - 1 - mapping["offset"]
    coordinates = mb.coordinates(system)[:, ca]
    indices = list(range(case["n_structures"]))
    if len(coordinates) != len(indices) or min(sites) < 1 or max(sites) >= len(ca) - 1:
        raise ValueError("Incomplete NH-R8 coordinates")
    values, rms, peak = [], [], []
    flags = {k: [] for k in screen.RULES}
    for i in indices:
        try:
            model = ir.network(msm.extract(system, structure_indices=i), ca, "anm12")
            eig = model.get_eigenvalues()
            np.testing.assert_array_equal(modal.window(eig), [0, 1, 2])
            values.append(eig[:4].tolist())
            moves = np.stack(
                [
                    modal.sample(model, coordinates[i], k, eig[0] / eig[k])
                    for k in range(3)
                ],
                axis=1,
            )
            r, p, decisions = screen.rank(coordinates[i], moves, sites)
        except Exception as exc:
            raise ValueError(f"Unresolved {code} structure_index={i}") from exc
        rms.append(r)
        peak.append(p)
        for key, decision in decisions.items():
            flags[key].append(decision.tolist())
    return dict(
        structure_indices=indices,
        positions=mapping["positions"],
        eigenvalues=values,
        rms=data.quantity(np.asarray(rms), "angstrom", f"screen.{code}.rms"),
        peak=data.quantity(np.asarray(peak), "angstrom", f"screen.{code}.peak"),
        flags=flags,
    )


def generate(directory):
    import ackredit

    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R8 inspection rules", context=versions) as cap,
        enm.attribution(),
    ):
        controls = screen.controls()
        maps = direction.mappings()
        panel = {
            code: protein(directory / (code + ".cif"), case, maps[code])
            for code, case in free.panel().items()
        }
        record("NH-R8 local geometry", [f"molsysmt:{msm.__version__}"])
        with ackredit.scope("NH-R8 controls and coordinate sources"):
            for ref, role, context in credits():
                key = "doi:" + ref["doi"]
                ackredit.register_item(id=key, **{"type": "article", **ref})
                ackredit.track_item(key, roles=[role], context=context)
    return dict(
        inputs=inputs(),
        versions=versions,
        budget=screen.BUDGET,
        missed_cost=screen.MISSED_COST,
        threshold=data.quantity(screen.THRESHOLD, "degree", "screen.threshold"),
        grid=data.quantity(np.asarray(modal.GRID), "angstrom", "screen.grid"),
        designs=modal.DESIGNS,
        signs=modal.SIGNS,
        controls=direction.archive_errors("screen.synthetic", dict(gap=controls)),
        panel=panel,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    args = parser.parse_args()
    raw = json.dumps(
        generate(args.coordinates), separators=(",", ":"), allow_nan=False
    ).encode()
    sys.stdout.buffer.write(gzip.compress(raw, mtime=0))
