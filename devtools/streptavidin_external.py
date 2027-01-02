"""Evaluate a fixed loop contrast on separate high-resolution streptavidin crystals."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import ligand_transfer as panel
from devtools.ligand_b_factors import CA, _model
from devtools.representation_inputs import HASHES, read_structure
from devtools.streptavidin_assembly import _assembly, _calibrate
from elastnetmt import pyunitwizard as puw

LOOP = range(45, 53)


def _profiles(directory, code, state, deposited, fits):
    system, assembly = _assembly(read_structure(directory, code))
    model = _model(system, "uniform", state == "retained", panel.PARTNER)
    sites = {}
    for chain in deposited:
        selection = f'({CA}) and chain_id=="{chain}"'
        ids, names = msm.get(
            system, selection=selection, group_id=True, group_name=True
        )
        if len(set(ids)) != len(ids):
            raise ValueError("Ambiguous chain residue numbering")
        rows = {int(i): dict(residue=name) for i, name in zip(ids, names, strict=True)}
        for predictor in panel.PREDICTORS:
            fit = fits["uniform", state, predictor, "node"]
            measured = enm.compare_b_factors(
                model, selection, predictor=predictor, scale_from=fit
            )
            predicted = puw.get_value(measured.predicted, to_unit="angstrom**2")
            for r, y, b, atom in zip(
                rows.values(),
                predicted,
                measured.observed_angstrom2,
                measured.atom_indices,
                strict=True,
            ):
                if "observed" in r and r["observed"] != b:
                    raise ValueError("Predictors do not share observations")
                r.update(observed=float(b), atom=int(atom), **{predictor: float(y)})
        sites[chain] = rows
    return dict(
        sha256=HASHES[code],
        protein_chains=assembly["protein_chains"],
        ligand_atoms=assembly["ligand_atoms"],
        chains=sites,
    )


def _contrast(free, bound):
    pairs = {}
    for apo, a in free["chains"].items():
        for holo, b in bound["chains"].items():
            shared = sorted(a.keys() & b.keys())
            assert all(a[i]["residue"] == b[i]["residue"] for i in shared)
            loop = np.isin(shared, list(LOOP))
            assert loop.sum() == 8
            result = {}
            for kind in ("observed", *panel.PREDICTORS):
                delta = np.array([b[i][kind] - a[i][kind] for i in shared])
                site, background = float(delta[loop].mean()), float(delta[~loop].mean())
                result[kind] = dict(
                    loop=site, background=background, excess=site - background
                )
            pairs[f"{apo}/{holo}"] = dict(shared=shared, readout=result)
    return pairs


def run(directory):
    with (
        ackredit.capture("Independent streptavidin crystallographic loop check") as cap,
        enm.attribution(),
    ):
        fits = _calibrate(directory)
        free = _profiles(directory, "3RY1", "deleted", "ABCD", fits)
        bound = _profiles(directory, "3RY2", "retained", "AB", fits)
        comparison = _contrast(free, bound)
        doi = "10.1107/S0907444911027806"
        key = "doi:" + doi
        ackredit.register_item(
            id=key,
            doi=doi,
            type="article",
            year=2011,
            title="Streptavidin and its biotin complex at atomic resolution",
            authors=[
                "Le Trong, Isolde",
                "Wang, Zhizhi",
                "Hyre, David E.",
                "Lybrand, Terry P.",
                "Stayton, Patrick S.",
                "Stenkamp, Ronald E.",
            ],
        )
        ackredit.track_item(
            key, roles=["scientific_background"], context={"loop_residues": list(LOOP)}
        )
    return dict(
        loop=list(LOOP),
        structures={"3RY1": free, "3RY2": bound},
        comparisons=comparison,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(
        json.dumps(
            run(parser.parse_args().directory), allow_nan=False, separators=(",", ":")
        )
    )
