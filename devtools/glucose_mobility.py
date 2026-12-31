"""Check 1V4S glucose deletion against independently assembled GNM pseudoinverses."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm

INPUTS = {
    "1V4S": "adaa363e69977f32d074bcb6d334fd0ebab9d5e5504f1cf47b41c51ecb860d1a",
    "1V4T": "2a0b6c26d27f8791398f816775eb43966a5b23d564a562b74a346496d1b6d664",
}
PROTEIN = 'chain_id=="A" and group_type=="amino acid" and atom_name=="CA"'
GLUCOSE = 'chain_id=="A" and group_name=="GLC" and group_id==500'
ACTIVATOR = 'chain_id=="A" and group_name=="MRK" and group_id==501'
ATOL = 1e-10


def _source(folder, code):
    path = folder / (code + ".pdb")
    if sha256(path.read_bytes()).hexdigest() != INPUTS[code]:
        raise ValueError(f"Different {code} input")
    return msm.convert(
        path, to_form="molsysmt.MolSys", structure_indices=0, get_missing_bonds=False
    )


def _ids(source, atoms):
    groups = np.asarray(
        msm.get(source, element="atom", selection=atoms, group_id=True), dtype=int
    )
    if len(set(groups)) != len(atoms):
        raise ValueError("Ambiguous chain A residue map")
    return groups


def _independent(source, atoms, receptor, cutoff):
    dist = msm.structure.get_distances(
        source, selection=atoms, structure_indices=0, pbc=False
    )
    matrix = enm.pyunitwizard.get_value(dist, to_unit="angstrom")[0]
    weights = (matrix <= cutoff).astype(float)
    np.fill_diagonal(weights, 0)
    kirchhoff = np.diag(weights.sum(axis=1)) - weights
    spectrum, vectors = np.linalg.eigh(kirchhoff)
    if np.count_nonzero(spectrum < ATOL) != 1:
        raise ValueError("Disconnected independent control")
    covariance = np.linalg.pinv(kirchhoff, hermitian=True)
    axis = np.searchsorted(atoms, receptor)
    np.testing.assert_array_equal(atoms[axis], receptor)
    block = covariance[np.ix_(axis, axis)]
    projector = np.eye(len(axis)) - 1 / len(axis)
    exploratory = {}
    for width in (1, 10, 20, 50):
        if np.isclose(spectrum[width], spectrum[width + 1], atol=ATOL, rtol=1e-8):
            raise ValueError("Truncation splits a degenerate subspace")
        exploratory[f"first_{width}"] = np.sum(
            vectors[axis, 1 : width + 1] ** 2 / spectrum[1 : width + 1], axis=1
        )
    exploratory["fraction_of_receptor_trace"] = block.diagonal() / np.trace(block)
    return (block.diagonal(), (projector @ block @ projector).diagonal()), exploratory


def _contrast(source, cutoff, retain_mrk):
    selection = f"({PROTEIN}) or ({GLUCOSE})"
    if retain_mrk:
        selection += f" or ({ACTIVATOR})"
    model = enm.GaussianNetworkModel(
        source, selection=selection, cutoff=f"{cutoff} angstrom", spring=1, pbc=False
    )
    comparison = enm.compare_partner_mobility(model, receptor=PROTEIN, partner=GLUCOSE)
    with TemporaryDirectory() as directory:
        archive = Path(directory) / "glucose.npz"
        comparison.save(archive)
        pair = enm.load_result(archive)
    receptor = pair.receptor_atoms
    assert len(pair.partner_atoms) == 12 and len(pair.background_atoms) == 23 * int(
        retain_mrk
    )
    ids = _ids(source, receptor)
    helix = (ids >= 117) & (ids <= 137)
    np.testing.assert_array_equal(ids[helix], np.arange(117, 138))
    errors = []
    alternatives = []
    for atoms, raw, centered in (
        (model.atom_indices, pair.with_partner, pair.centered_with_partner),
        (
            np.setdiff1d(model.atom_indices, pair.partner_atoms),
            pair.without_partner,
            pair.centered_without_partner,
        ),
    ):
        expected, profiles = _independent(source, atoms, receptor, cutoff)
        alternatives.append(profiles)
        for observed, target in zip((raw, centered), expected, strict=True):
            np.testing.assert_allclose(observed, target, atol=ATOL, rtol=0)
            errors.append(float(np.max(np.abs(observed - target))))
    if pair.centered_delta.max() > ATOL:
        raise ValueError("Positive centered change on adding passive springs")

    def stats(values):
        return dict(
            increased=int((values > ATOL).sum()),
            decreased=int((values < -ATOL).sum()),
            minimum=float(values.min()),
            maximum=float(values.max()),
            residue_at_maximum=int(ids[np.argmax(values)]),
            helix_increased=int((values[helix] > ATOL).sum()),
            helix_mean=float(np.mean(values[helix])),
        )

    return dict(
        cutoff_angstrom=cutoff,
        receptor_nodes=len(ids),
        glucose_nodes=len(pair.partner_atoms),
        background_mrk_nodes=len(pair.background_atoms),
        raw=stats(pair.delta),
        centered=stats(pair.centered_delta),
        post_hoc_diagnostics={
            key: stats(values - alternatives[1][key])
            for key, values in alternatives[0].items()
        },
        max_abs_error=max(errors),
        source_structure_index=pair.structure_index,
        solver=pair.parameters["model"]["solver"],
    )


def run(folder):
    with ackredit.capture("Glucokinase GNM origins") as cap, enm.attribution():
        source = _source(folder, "1V4S")
        apo = _source(folder, "1V4T")
        mapped = [_ids(s, msm.select(s, selection=PROTEIN)) for s in (source, apo)]
        cases = [
            _contrast(source, cutoff, retain)
            for cutoff, retain in ((7.5, False), (7.5, True), (10, False))
        ]
    return dict(
        input_sha256=INPUTS,
        structure_index=0,
        receptor=PROTEIN,
        ligand=GLUCOSE,
        optional_background=ACTIVATOR,
        pbc=False,
        spring=1,
        n_modes="all",
        tolerance=ATOL,
        units="dimensionless",
        helix_group_ids=[117, 137],
        receptor_mapping=dict(
            bound=len(mapped[0]),
            open=len(mapped[1]),
            shared=len(np.intersect1d(*mapped)),
            missing_from_open=np.setdiff1d(*mapped).tolist(),
            missing_from_bound=np.setdiff1d(*mapped[::-1]).tolist(),
        ),
        cases=cases,
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    print(json.dumps(run(parser.parse_args().folder), allow_nan=False, indent=2))
