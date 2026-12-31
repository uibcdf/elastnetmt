"""Compare common receptor frames and preselected MBP site controls."""

import argparse
import json
from pathlib import Path

import ackredit
import numpy as np

import elastnetmt as enm
from devtools import mbp_geometry as geo

TOLERANCE = 1e-10


def _model(entry, cls, cutoff, *, complex=False):
    atoms = entry.nodes["R"]
    if complex:
        atoms = np.union1d(atoms, entry.nodes["S"])
    model = cls(
        entry.system,
        selection=f"atom_index in {atoms.tolist()}",
        cutoff=f"{cutoff} angstrom",
        pbc=False,
    )
    np.testing.assert_array_equal(model.atom_indices, atoms)
    return model


def _controls(entry, site, cls, cutoff):
    model = _model(entry, cls, cutoff)
    group = dict(zip(model.atom_indices.tolist(), entry.ids.tolist(), strict=True))
    match = enm.match_reporter_controls(
        model,
        geo.mapped_indices(entry.ids, site),
        geo.mapped_indices(entry.ids, geo.PROBE_RESIDUES),
        distance_tolerance="2 angstrom",
        degree_tolerance=1,
    )

    def labeled(row):
        return dict(residue=group[row["atom_index"]], **row)

    return [
        {**labeled(row), "controls": [labeled(c) for c in row["controls"]]}
        for row in match["reporters"]
    ]


def _panel(apo, bound, cls, cutoff):
    controls = {e.code: _controls(e, bound.wall, cls, cutoff) for e in (apo, bound)}
    model = _model(bound, cls, cutoff, complex=True)
    match = enm.compare_partner_mobility(
        model,
        *[np.searchsorted(model.atom_indices, bound.nodes[k]) for k in ("R", "S")],
    )
    np.testing.assert_array_equal(match.receptor_atoms, bound.nodes["R"])
    assert match.internal_delta.max() <= TOLERANCE
    profiles = dict(zip(bound.ids.tolist(), match.rows(), strict=True))
    reporters = []
    for first, second in zip(*controls.values(), strict=True):
        position = first["residue"]
        assert second["residue"] == position
        pool = sorted(
            set.intersection(
                *[{c["residue"] for c in row["controls"]} for row in (first, second)]
            )
        )
        reporters.append(
            dict(
                residue=position,
                profile=profiles[position],
                common_controls=[dict(residue=i, **profiles[i]) for i in pool],
            )
        )
    return dict(
        cutoff_angstrom=cutoff,
        matched=controls,
        reporters=reporters,
        increases={
            key: int(np.sum(getattr(match, key) > TOLERANCE))
            for key in ("delta", "centered_delta", "internal_delta")
        },
        translation_variance_delta=match.translation_variance_delta,
        maximum_internal_delta=float(match.internal_delta.max()),
    )


def run(directory):
    with ackredit.capture("Common MBP receptor controls") as cap, enm.attribution():
        apo, bound = [
            geo.prepare(code, directory / f"{code}.pdb") for code in ("1OMP", "1ANF")
        ]
        if apo.names != bound.names:
            raise ValueError("Unmatched receptor sequences")
        panels = {
            name: _panel(apo, bound, cls, cutoff)
            for name, cls, cutoff in (
                ("GNM", enm.GaussianNetworkModel, 8),
                ("ANM", enm.AnisotropicNetworkModel, 12),
            )
        }
        geo.credit_probe()
        geo.credit_sources(include_assembly=False)
    return dict(
        sha256={e.code: geo.SOURCES[e.code] for e in (apo, bound)},
        wall=bound.wall,
        receptor_count=len(bound.ids),
        partner_count=len(bound.nodes["S"]),
        distance_tolerance_nm=0.2,
        degree_tolerance=1,
        positive_threshold=TOLERANCE,
        panels=panels,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), allow_nan=False, indent=2))
