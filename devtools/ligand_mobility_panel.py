"""Test the full-spectrum deletion contrast on Kumar and Jernigan's Table 1."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np
import scipy
from scipy.sparse.csgraph import connected_components

import elastnetmt as enm

PANEL = {
    "3O2M": (
        ["46A"],
        "f4d423836c1fce9670edc78075172c149669e3b743179bdb866fc297d417154f",
    ),
    "4JAF": (
        ["NAI"],
        "22399f239794f815dc241a16b9a9863716ff5881bf5c92cf31e4fcb712be22d0",
    ),
    "2RDE": (
        ["C2E"],
        "890c3e0e09d20a6bb6383b97ee1655a39a85646139399ed54cf5a16ad66ee247",
    ),
    "1M8P": (
        ["PPS"],
        "a9284e88a18b72b987bc81b99b0ca04878ae4a60b3bd6b92602ae7c0b606e178",
    ),
    "3ETE": (
        ["GTP"],
        "edde900160899abb78e2406006d2a553c45001cf050e73df97e54239c72b8a2b",
    ),
    "1W96": (
        ["S1A"],
        "f8ce8a99bce1e6d237d13aa9fff8e61f9e7db6ab451f5761053876f617e8b10f",
    ),
    "3EPS": (
        ["ATP", "AMP", "MG"],
        "df0f0dffabeb909cde40b82d307519c3f902c83a8af6b25a7e07dac8fad69d4e",
    ),
    "3H30": (
        ["RFZ"],
        "83b17c685bee58b1e73d6cf091cc83686db4f63baa9bf1527d52a589bd88c4bd",
    ),
    "2LDB": (
        ["FBP"],
        "f8ed91fc97b7524a8044d1fd0b4259abbb6a8feab5e2f71fa16922886dcba44e",
    ),
}
CA = 'group_type=="amino acid" and atom_name=="CA"'
ATOL = 1e-10
LIMIT = 1800
DEFERRED = ("1M8P", "3ETE")
CUTOFF = 7.5


def _stats(delta):
    pos = int(np.argmax(delta))
    return dict(
        increased=int(np.count_nonzero(delta > ATOL)),
        decreased=int(np.count_nonzero(delta < -ATOL)),
        neutral=int(np.count_nonzero(np.abs(delta) <= ATOL)),
        minimum=float(np.min(delta)),
        maximum=float(delta[pos]),
        maximum_position=pos,
    )


def _summarize(profiles):
    """Compute both reference conventions and the trace diagnostic on one axis."""
    b, c, b_centered, c_centered = (
        np.asarray(profiles[key], dtype=float)
        for key in (
            "without_partner",
            "with_partner",
            "centered_without_partner",
            "centered_with_partner",
        )
    )
    for row in (b, c, b_centered, c_centered):
        if (
            row.shape != b.shape
            or row.ndim != 1
            or not np.isfinite(row).all()
            or np.any(row <= 0)
        ):
            raise ValueError(
                "Expected finite positive values on the same receptor axis"
            )
    if (c_centered - b_centered).max() > ATOL:
        raise ValueError("A passive partner increased a receptor-centred variance")
    fractions = c / c.sum() - b / b.sum()
    np.testing.assert_allclose(fractions.sum(), 0, atol=ATOL, rtol=0)
    return dict(
        raw=_stats(c - b),
        centered=_stats(c_centered - b_centered),
        fraction_of_receptor_trace=_stats(fractions),
    )


def _matrix_control(source, atoms, receptor):
    """Rebuild the Laplacian independently and solve on the zero-mean subspace."""
    d = msm.structure.get_distances(
        source, selection=atoms, structure_indices=0, pbc=False
    )
    mask = enm.pyunitwizard.get_value(d, to_unit="angstrom")[0] <= CUTOFF
    np.fill_diagonal(mask, False)
    components = connected_components(mask, directed=False, return_labels=False)
    if components != 1:
        return int(components), None
    laplacian = -mask.astype(float)
    np.fill_diagonal(laplacian, mask.sum(axis=1))
    j = 1 / len(atoms)
    covariance = np.linalg.inv(laplacian + j) - j
    idx = np.searchsorted(atoms, receptor)
    np.testing.assert_array_equal(atoms[idx], receptor)
    block = covariance[np.ix_(idx, idx)]
    diagonal = block.diagonal().copy()
    return 1, (diagonal, diagonal - 2 * block.mean(axis=0) + block.mean())


def _one(path, names, digest, limit, dense_memory_mib):
    if not path.is_file():
        return dict(status="missing_input"), None
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected PDB revision for {path.stem}")
    source = msm.convert(
        path, to_form="molsysmt.MolSys", structure_indices=0, get_missing_bonds=False
    )
    alt = msm.get(source, element="atom", alternate_location=True)
    available = (alt[0] if alt else None) or {}
    use = [int(i) for i, item in available.items() if "A" in item["location_id"]]
    if use:
        msm.build.solve_atoms_with_alternate_location(
            source, selection=use, location_id="A", structure_indices=0
        )
    receptor = np.asarray(msm.select(source, selection=CA), dtype=int)
    parts = {
        name: np.asarray(
            msm.select(
                source, selection=f'group_name=="{name}" and atom_type not in ["H","D"]'
            ),
            dtype=int,
        )
        for name in names
    }
    ligand = np.sort(np.concatenate(list(parts.values())))
    groups = np.asarray(msm.get(source, element="atom", group_index=True))
    info = dict(
        alternate_A_atoms=use,
        other_alternate_atoms=[
            int(i) for i in available if "A" not in available[i]["location_id"]
        ],
        receptor_nodes=len(receptor),
        ligand_nodes=len(ligand),
        copies={k: len(np.unique(groups[v])) for k, v in parts.items()},
    )
    if any(len(v) == 0 for v in parts.values()):
        return dict(info, status="missing_compound"), None
    if (
        len(receptor) < 2
        or len(np.unique(groups[receptor])) != len(receptor)
        or np.intersect1d(groups[receptor], groups[ligand]).size
    ):
        return dict(info, status="ambiguous_axis"), None
    atoms = np.union1d(receptor, ligand)
    if len(atoms) > limit:
        return dict(info, status="size_limit"), None
    cb, check_b = _matrix_control(source, receptor, receptor)
    cc, check_c = _matrix_control(source, atoms, receptor)
    info.update(components_without=cb, components_with=cc)
    if cb != 1 or cc != 1:
        return dict(info, status="disconnected"), None
    model = enm.GaussianNetworkModel(
        source,
        selection=f"atom_index in {atoms.tolist()}",
        cutoff=f"{CUTOFF} angstrom",
        pbc=False,
        spring=1,
    )
    np.testing.assert_array_equal(model.atom_indices, atoms)
    pair = enm.compare_partner_mobility(
        model,
        np.searchsorted(atoms, receptor),
        np.searchsorted(atoms, ligand),
        dense_memory_mib=dense_memory_mib,
    )
    np.testing.assert_array_equal(pair.receptor_atoms, receptor)
    np.testing.assert_array_equal(pair.partner_atoms, ligand)
    errors = []
    profiles = dict(
        receptor_atoms=receptor.tolist(),
        partner_atoms=ligand.tolist(),
        group_indices=groups[receptor].tolist(),
    )
    for label in ("chain_id", "group_id"):
        profiles[label] = [
            str(x)
            for x in msm.get(
                source, element="atom", selection=receptor, **{label: True}
            )
        ]
    for condition, control in (("without_partner", check_b), ("with_partner", check_c)):
        for key, expected in zip(
            (condition, "centered_" + condition), control, strict=True
        ):
            values = getattr(pair, key)
            np.testing.assert_allclose(values, expected, rtol=0, atol=ATOL)
            errors.append(float(np.max(np.abs(values - expected))))
            profiles[key] = values.tolist()
    return dict(
        info,
        status="measured",
        maximum_control_error=max(errors),
        **_summarize(profiles),
    ), profiles


def run(folder, profile_path, *, deferred=False):
    """Keep the two larger calculations separate from the initial receipt."""
    records, profiles = {}, {}
    limit, workspace = (3200, 512) if deferred else (LIMIT, 256)
    with (
        ackredit.capture("GNM deletion panel from Table 1") as capture,
        enm.attribution(),
    ):
        for code in DEFERRED if deferred else PANEL:
            names, digest = PANEL[code]
            info, data = _one(folder / f"{code}.pdb", names, digest, limit, workspace)
            records[code] = dict(ligands=names, sha256=digest, **info)
            if data is not None:
                profiles[code] = data
    payload = json.dumps(profiles, separators=(",", ":"), allow_nan=False).encode()
    profile_path.write_bytes(gzip.compress(payload, mtime=0))
    return dict(
        structure_index=0,
        assembly="asymmetric unit",
        cutoff_angstrom=CUTOFF,
        pbc=False,
        n_modes="all",
        spring=1,
        receptor=CA,
        units="dimensionless",
        tolerance=ATOL,
        node_limit=limit,
        dense_memory_mib=workspace,
        measured=len(profiles),
        cases=records,
        uncompressed_profile_sha256=sha256(payload).hexdigest(),
        versions={m.__name__: m.__version__ for m in (enm, msm, np, scipy, ackredit)},
        attribution=capture.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("profiles", type=Path, help="Destination for per-site JSON.gz")
    parser.add_argument(
        "--deferred",
        action="store_true",
        help="Run only 1M8P and 3ETE with a separate 3200-node budget",
    )
    args = parser.parse_args()
    print(
        json.dumps(
            run(args.folder, args.profiles, deferred=args.deferred),
            indent=2,
            allow_nan=False,
        )
    )
